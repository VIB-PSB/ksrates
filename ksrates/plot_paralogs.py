import pandas
import sys
import os
import logging
from ksrates.utils import init_logging
import ksrates.fc_plotting as fcPlot
import matplotlib.pyplot as plt
import ksrates.fc_extract_ks_list as fc_extract_ks_list
import ksrates.fc_check_input as fcCheck
import ksrates.fc_configfile as fcConf
import ksrates.fc_ks_database_utilities as fcKsDbUtil
import ksrates.fc_ks_database_paralog as fcKsDbPara
from ksrates.fc_rrt_correction import _ADJUSTMENT_TABLE
from ksrates.fc_plotting import _MIXED_ADJUSTED_PLOT_FILENAME, _MIXED_UNADJUSTED_PLOT_FILENAME, _OTHER_MIXED_PLOTS_SUBDIR
from ksrates.fc_wgd import _OUTPUT_KS_FILE_PATTERN_PARA, _OUTPUT_KS_FILE_PATTERN_ANCHORS, _OUTPUT_KS_FILE_PATTERN_RR_OMCL
from wgd_ksrates.viz import filter_compute_weights

def plot_paralogs_distr(config_file, expert_config_file, correction_table_file, paralog_tsv_file, anchors_ks_tsv_file, rec_ret_tsv_file):
    # INPUT
    config = fcConf.Configuration(config_file, expert_config_file)
    init_logging("Generating mixed paralog and ortholog distributions", config.get_logging_level())
    logging.info("Loading parameters and input files")

    # GET PARAMETERS and INPUT FILES
    species = config.get_species()
    latin_name = config.get_latin_names().get(species)
    # Get analysis type
    paranome_analysis = config.get_paranome()
    colinearity_analysis = config.get_colinearity()
    reciprocal_retention_analysis = config.get_reciprocal_retention()
    # Get parameters related to reciprocal retention pipeline
    num_gfs = config.get_num_reciprocal_retention_gfs(reciprocal_retention_analysis) # Number of top gene families
    bottom = config.use_bottom_gfs_instead_of_top(reciprocal_retention_analysis) # Use actually the BOTTOM GFs instead of the top ones (number of bottom GFs remains defined by "top" variable)
    rank_type = config.get_reciprocal_retention_rank_type(reciprocal_retention_analysis) # Rank type (only "lambda" supported)
    use_ks_database_server = config.use_ks_database_server() # Whether to use the collective Ks database (default: no)
    ks_db_path = config.get_ks_database_server() # address file for the shared sqld-backed Ks database

    # By default the pipeline uses the TOP-ranked reciprocally retained GFs.
    # However, for comparison purposes, the user might want to use the BOTTOM GFs (e.g. the bottom 2000 ones)
    if bottom == False:
        top_or_bottom = "top"
    else:
        top_or_bottom = "bottom"

    if not colinearity_analysis and not paranome_analysis and not reciprocal_retention_analysis:
        logging.error('At least one of the "paranome" or "collinearity" or "reciprocal_retention" parameters in the configuration file needs to be set to "yes".')
        logging.error("Exiting.")
        sys.exit(1)

    # GET PARALOG KS DATA, EITHER FROM DATABASE OR FROM ORIGINAL KS TSV FILES

    # Assume there is no database data for any analysis type, until proven otherwise below
    db_paranome_data = None
    db_anchors_data = None
    db_recret_data = None

    # If database usage was enabled in expert config, look up this species' data for each analysis type.
    # Each lookup is an indexed single-row read: it doesn't load data for any other species.
    if use_ks_database_server:
        fcKsDbUtil.initialize_or_exit(ks_db_path) # fail fast if the requested database cannot be used
        if paranome_analysis:
            db_paranome_data = fcKsDbPara.read_analysis_data(ks_db_path, latin_name, 'paranome')
        if colinearity_analysis:
            db_anchors_data = fcKsDbPara.read_analysis_data(ks_db_path, latin_name, 'anchors')
        if reciprocal_retention_analysis:
            db_recret_data = fcKsDbPara.read_analysis_data(ks_db_path, latin_name, 'recret')

    # If the species' Ks data is not available in the database, use the original paralog TSV files as fallback
    paralog_tsv_file_required = paranome_analysis and db_paranome_data is None
    anchors_tsv_file_required = colinearity_analysis and db_anchors_data is None
    recret_tsv_file_required = reciprocal_retention_analysis and db_recret_data is None

    if paralog_tsv_file_required:
        default_path_paralog_tsv_file = os.path.join("paralog_distributions", f"wgd_{species}", _OUTPUT_KS_FILE_PATTERN_PARA.format(species))
        paralog_tsv_file = fcCheck.get_argument_path(paralog_tsv_file, default_path_paralog_tsv_file, "Paralog Ks TSV file")
        if paralog_tsv_file == "":
            logging.error(f"Paralog Ks TSV file not found at default position [{default_path_paralog_tsv_file}].")
    if anchors_tsv_file_required:
        default_path_anchors_tsv_file = os.path.join("paralog_distributions", f"wgd_{species}", _OUTPUT_KS_FILE_PATTERN_ANCHORS.format(species))
        anchors_ks_tsv_file = fcCheck.get_argument_path(anchors_ks_tsv_file, default_path_anchors_tsv_file, "Anchor pair Ks TSV file")
        if anchors_ks_tsv_file == "":
            logging.error(f"Anchor pair Ks TSV file not found at default position [{default_path_anchors_tsv_file}].")
    if recret_tsv_file_required:
        default_path_rec_ret_tsv_file = os.path.join("paralog_distributions", f"wgd_{species}", _OUTPUT_KS_FILE_PATTERN_RR_OMCL.format(species, top_or_bottom, num_gfs))
        rec_ret_tsv_file = fcCheck.get_argument_path(rec_ret_tsv_file, default_path_rec_ret_tsv_file, "Reciprocally retained paralog Ks TSV file")
        if rec_ret_tsv_file == "":
            logging.error(f"Reciprocally retained paralog Ks TSV file not found at default position [{default_path_rec_ret_tsv_file}].")

    # Exit if both the database source and the original Ks TSV source have failed
    if (paralog_tsv_file_required and paralog_tsv_file == "") or (anchors_tsv_file_required and anchors_ks_tsv_file == "") or (recret_tsv_file_required and rec_ret_tsv_file == ""):
        logging.error("Exiting")
        sys.exit(1)


    # Creating folders for output files
    output_folder = os.path.join("rate_adjustment", f"{species}")
    if not os.path.exists(output_folder):
        os.makedirs(output_folder)
        logging.info(f"Generating output folder [{output_folder}]")

    # Get correction results TSV file
    # If correction_table is (still) missing, it will be equal to empty string (""), but the script will not exit
    default_path_correction_table_file = os.path.join(output_folder, f"{_ADJUSTMENT_TABLE.format(species)}")
    correction_table_file = fcCheck.get_argument_path(correction_table_file, default_path_correction_table_file, "Rate-adjustment table file")
    if correction_table_file == "": # it means that the correction_table is not present or available yet
        logging.warning("Rate-adjustment data are not available yet, only paralog distribution will be plotted.")
        correction_table_available = False
    else:
        with open(correction_table_file, "r") as f:
            correction_table = pandas.read_csv(f, sep="\t")
            if correction_table.shape[0] == 0:
                logging.warning(f"Rate-adjustment table file is present but doesn't contain any data: rate-adjusted divergences will not be plotted.")
                correction_table_available = False
            else:
                correction_table_available = True

    # Getting the choice on how to deal with the presence of multiple corrections for the same divergent pair
    # due to the use of multiple trios/outgroup during correction
    # Available options:
    #  - 'mean among outgroups': taking the average of the corrected peaks
    #  - 'best outgroup': taking the corrected peak coming from the best outgroup, which is the one with smallest OC segment
    consensus_peak_for_multiple_outgroups = config.get_consensus_peak_for_multiple_outgroups()

    # Get other parameters
    max_ks_para = config.get_max_ks_para()
    min_ks_anchors = config.get_min_ks_anchors()
    bin_width_para = config.get_bin_width_para()
    bin_list = fcPlot.get_bins(max_ks_para, bin_width_para)
    x_max_lim = config.get_x_max_lim()
    y_lim = config.get_y_lim()  # by default it's "None"
    color_list = config.get_color_list()  # colors for vertical lines depicting speciation events
    kde_bandwidth_modifier = config.get_kde_bandwidth_modifier() # get the modifier to adjust KDE fitting
    plot_correction_arrows = config.plot_correction_arrows()
    peak_stats = config.get_peak_stats() # default is mode (other option, median)
    ks_plots_in_log_scale = config.get_ks_plots_in_log_scale() # also draw the plots on a log Ks axis (default: no)

    # -----------------------------------------------------------------------------

    # GETTING THE PARALOG KS VALUES AND WEIGHTS
    if paranome_analysis:
        paranome_list = None
        paranome_weights = None
        if db_paranome_data is not None:
            # Reconstruct dataframe from database and recalculate weights
            paranome_df = filter_compute_weights(pandas.DataFrame(db_paranome_data), min_ks=0.005, max_ks=max_ks_para)
            paranome_list = paranome_df["Ks"].to_list()
            paranome_weights = paranome_df["WeightOutliersExcluded"].to_list()
            logging.info(f"Using paranome Ks list from database for [{species}] (weights recalculated for Ks <= {max_ks_para})")
        else:
            # Fall back to TSV file if database not available or empty
            # Get paranome Ks values within the requested range and recalculate their associated weight
            paranome_list, paranome_weights = fc_extract_ks_list.ks_list_from_tsv(paralog_tsv_file, max_ks_para, "paralogs")

    if colinearity_analysis:
        anchors_list = None
        anchors_weights = None
        if db_anchors_data is not None:
            # Reconstruct dataframe from database and recalculate weights
            anchors_df = filter_compute_weights(pandas.DataFrame(db_anchors_data), min_ks=min_ks_anchors, max_ks=max_ks_para)
            anchors_list = anchors_df["Ks"].to_list()
            anchors_weights = anchors_df["WeightOutliersExcluded"].to_list()
            logging.info(f"Using anchor Ks list from database for [{species}] (weights recalculated for {min_ks_anchors} <= Ks <= {max_ks_para})")
        else:
            # Fall back to TSV file if database not available or empty
            # Get anchor pair Ks values within the requested range (using min_ks_anchors) and recalculate their associated weight
            anchors_list, anchors_weights = fc_extract_ks_list.ks_list_from_tsv(anchors_ks_tsv_file, max_ks_para, "anchor pairs", min_ks=min_ks_anchors)

        if len(anchors_list) == 0:
            logging.warning(f"No anchor pairs found! Maybe check your (gene) IDs between "
                            f"anchor pairs file [{_OUTPUT_KS_FILE_PATTERN_ANCHORS.format(species)}] and"
                            f"whole-paranome file [{_OUTPUT_KS_FILE_PATTERN_PARA.format(species)}]")

    if reciprocal_retention_analysis:
        rec_ret_list = None
        rec_ret_weights = None
        if db_recret_data is not None:
            # Reconstruct dataframe from database and recalculate weights
            recret_df = filter_compute_weights(pandas.DataFrame(db_recret_data), min_ks=0.005, max_ks=max_ks_para)
            rec_ret_list = recret_df["Ks"].to_list()
            rec_ret_weights = recret_df["WeightOutliersExcluded"].to_list()
            logging.info(f"Using reciprocally retained Ks list from database for [{species}] (weights recalculated for 0.005 <= Ks <= {max_ks_para})")
        else:
            # Fall back to TSV file if database not available or empty
            # Get recret Ks values within the requested range and recalculate their associated weight
            rec_ret_list, rec_ret_weights = fc_extract_ks_list.ks_list_from_tsv(rec_ret_tsv_file, max_ks_para, "reciprocally retained")

    # Each plot is drawn on a linear Ks axis and, if required, also on a log Ks axis.
    # The log Ks plots use bins of width bin_width_para in ln Ks and set their own height, since y_lim is meant for the linear plots.
    axis_scales = [(False, bin_list, y_lim)]
    if ks_plots_in_log_scale:
        axis_scales.append((True, fcPlot.get_bins(max_ks_para, bin_width_para, log_scale=True), None))
    for log_scale, plot_bin_list, plot_y_lim in axis_scales:
        # GENERATING MIXED DISTRIBUTION PLOT
        logging.info("")
        if log_scale:
            logging.info("Drawing the mixed plots again on a log Ks axis")
        ax_uncorr_list, ax_corr_list = [], []
        ax_uncorr_include_para, ax_corr_include_para= [], []
        ax_uncorr_include_col, ax_corr_include_col= [], []
        ax_uncorr_include_rr, ax_corr_include_rr= [], []

        # Generate the mixed plot with a single data type (e.g. paranome) for any required data_type
        if paranome_analysis:
            logging.info(f"Plotting paranome Ks distribution for species [{species}]")
            fig_uncorr_para, ax_uncorr_para = fcPlot.generate_mixed_plot_figure(latin_name, x_max_lim, plot_y_lim, 
                                        "un-corrected", correction_table_available, plot_correction_arrows,
                                        paranome_data=paranome_analysis, num_gfs=num_gfs, rank_type=rank_type, log_scale=log_scale)
            fig_corr_para, ax_corr_para = fcPlot.generate_mixed_plot_figure(latin_name, x_max_lim, plot_y_lim, 
                                        "corrected", correction_table_available, plot_correction_arrows,
                                        paranome_data=paranome_analysis, num_gfs=num_gfs, rank_type=rank_type, log_scale=log_scale)
            ax_uncorr_include_para.append(ax_uncorr_para)
            ax_corr_include_para.append(ax_corr_para)
            ax_uncorr_list.append(ax_uncorr_para)
            ax_corr_list.append(ax_corr_para)

        if colinearity_analysis:
            logging.info(f"Plotting anchor pair Ks distribution for species [{species}]")
            fig_uncorr_col, ax_uncorr_col = fcPlot.generate_mixed_plot_figure(latin_name, x_max_lim, plot_y_lim, 
                                        "un-corrected", correction_table_available, plot_correction_arrows,
                                        colinearity_data=colinearity_analysis, num_gfs=num_gfs, rank_type=rank_type, log_scale=log_scale)
            fig_corr_col, ax_corr_col = fcPlot.generate_mixed_plot_figure(latin_name, x_max_lim, plot_y_lim, 
                                        "corrected", correction_table_available, plot_correction_arrows,
                                        colinearity_data=colinearity_analysis, num_gfs=num_gfs, rank_type=rank_type, log_scale=log_scale)
            ax_uncorr_include_col.append(ax_uncorr_col)
            ax_corr_include_col.append(ax_corr_col)
            ax_uncorr_list.append(ax_uncorr_col)
            ax_corr_list.append(ax_corr_col)

        if reciprocal_retention_analysis:
            logging.info(f"Plotting reciprocally retained paralog Ks distribution for species [{species}]")
            fig_uncorr_rr, ax_uncorr_rr = fcPlot.generate_mixed_plot_figure(latin_name, x_max_lim, plot_y_lim, 
                                        "un-corrected", correction_table_available, plot_correction_arrows,
                                        reciprocal_retention_data=reciprocal_retention_analysis, num_gfs=num_gfs, rank_type=rank_type, log_scale=log_scale)
            fig_corr_rr, ax_corr_rr = fcPlot.generate_mixed_plot_figure(latin_name, x_max_lim, plot_y_lim, 
                                        "corrected", correction_table_available, plot_correction_arrows,
                                        reciprocal_retention_data=reciprocal_retention_analysis, num_gfs=num_gfs, rank_type=rank_type, log_scale=log_scale)
            ax_uncorr_include_rr.append(ax_uncorr_rr)
            ax_corr_include_rr.append(ax_corr_rr)
            ax_uncorr_list.append(ax_uncorr_rr)
            ax_corr_list.append(ax_corr_rr)

        # Generate the mixed plot for any required pair of data types (e.g. paranome and anchors)
        if paranome_analysis and colinearity_analysis:
            logging.info(f"Plotting paranome and anchor pairs Ks distributions for species [{species}]")
            fig_uncorr_para_col, ax_uncorr_para_col = fcPlot.generate_mixed_plot_figure(latin_name, x_max_lim, plot_y_lim, 
                                        "un-corrected", correction_table_available, plot_correction_arrows,
                                        paranome_data=paranome_analysis, colinearity_data=colinearity_analysis,
                                        num_gfs=num_gfs, rank_type=rank_type, log_scale=log_scale)
            fig_corr_para_col, ax_corr_para_col = fcPlot.generate_mixed_plot_figure(latin_name, x_max_lim, plot_y_lim, 
                                        "corrected", correction_table_available, plot_correction_arrows,
                                        paranome_data=paranome_analysis, colinearity_data=colinearity_analysis,
                                        num_gfs=num_gfs, rank_type=rank_type, log_scale=log_scale)
            ax_uncorr_include_para.append(ax_uncorr_para_col)
            ax_corr_include_para.append(ax_corr_para_col)
            ax_uncorr_include_col.append(ax_uncorr_para_col)
            ax_corr_include_col.append(ax_corr_para_col)
            ax_uncorr_list.append(ax_uncorr_para_col)
            ax_corr_list.append(ax_corr_para_col)

        if paranome_analysis and reciprocal_retention_analysis:
            logging.info(f"Plotting paranome and reciprocally retained paralog Ks distributions for species [{species}]")
            fig_uncorr_para_rr, ax_uncorr_para_rr = fcPlot.generate_mixed_plot_figure(latin_name, x_max_lim, plot_y_lim, 
                                        "un-corrected", correction_table_available, plot_correction_arrows,
                                        paranome_data=paranome_analysis, reciprocal_retention_data=reciprocal_retention_analysis,
                                        num_gfs=num_gfs, rank_type=rank_type, log_scale=log_scale)
            fig_corr_para_rr, ax_corr_para_rr = fcPlot.generate_mixed_plot_figure(latin_name, x_max_lim, plot_y_lim, 
                                        "corrected", correction_table_available, plot_correction_arrows,
                                        paranome_data=paranome_analysis, reciprocal_retention_data=reciprocal_retention_analysis,
                                        num_gfs=num_gfs, rank_type=rank_type, log_scale=log_scale)
            ax_uncorr_include_para.append(ax_uncorr_para_rr)
            ax_corr_include_para.append(ax_corr_para_rr)
            ax_uncorr_include_rr.append(ax_uncorr_para_rr)
            ax_corr_include_rr.append(ax_corr_para_rr)
            ax_uncorr_list.append(ax_uncorr_para_rr)
            ax_corr_list.append(ax_corr_para_rr)

        if colinearity_analysis and reciprocal_retention_analysis:
            logging.info(f"Plotting anchor pairs and reciprocally retained paralog Ks distributions for species [{species}]")
            fig_uncorr_col_rr, ax_uncorr_col_rr = fcPlot.generate_mixed_plot_figure(latin_name, x_max_lim, plot_y_lim, 
                                        "un-corrected", correction_table_available, plot_correction_arrows,
                                        colinearity_data=colinearity_analysis, reciprocal_retention_data=reciprocal_retention_analysis,
                                        num_gfs=num_gfs, rank_type=rank_type, log_scale=log_scale)
            fig_corr_col_rr, ax_corr_col_rr = fcPlot.generate_mixed_plot_figure(latin_name, x_max_lim, plot_y_lim, 
                                        "corrected", correction_table_available, plot_correction_arrows,
                                        colinearity_data=colinearity_analysis, reciprocal_retention_data=reciprocal_retention_analysis,
                                        num_gfs=num_gfs, rank_type=rank_type, log_scale=log_scale)
            ax_uncorr_include_col.append(ax_uncorr_col_rr)
            ax_corr_include_col.append(ax_corr_col_rr)
            ax_uncorr_include_rr.append(ax_uncorr_col_rr)
            ax_corr_include_rr.append(ax_corr_col_rr)
            ax_uncorr_list.append(ax_uncorr_col_rr)
            ax_corr_list.append(ax_corr_col_rr)

        # Generate the mixed plot for the three data types altogether if required by configuration
        if paranome_analysis and colinearity_analysis and reciprocal_retention_analysis:
            logging.info(f"Plotting paranome, anchor pairs and reciprocally retained paralog Ks distributions for species [{species}]")
            fig_uncorr_para_col_rr, ax_uncorr_para_col_rr = fcPlot.generate_mixed_plot_figure(latin_name, x_max_lim, plot_y_lim, 
                                        "un-corrected", correction_table_available, plot_correction_arrows,
                                        paranome_data=paranome_analysis, colinearity_data=colinearity_analysis,
                                        reciprocal_retention_data=reciprocal_retention_analysis, num_gfs=num_gfs, rank_type=rank_type, log_scale=log_scale)
            fig_corr_para_col_rr, ax_corr_para_col_rr = fcPlot.generate_mixed_plot_figure(latin_name, x_max_lim, plot_y_lim, 
                                        "corrected", correction_table_available, plot_correction_arrows,
                                        paranome_data=paranome_analysis, colinearity_data=colinearity_analysis,
                                        reciprocal_retention_data=reciprocal_retention_analysis, num_gfs=num_gfs, rank_type=rank_type, log_scale=log_scale)
            ax_uncorr_include_para.append(ax_uncorr_para_col_rr)
            ax_corr_include_para.append(ax_corr_para_col_rr)
            ax_uncorr_include_col.append(ax_uncorr_para_col_rr)
            ax_corr_include_col.append(ax_corr_para_col_rr)
            ax_uncorr_include_rr.append(ax_uncorr_para_col_rr)
            ax_corr_include_rr.append(ax_corr_para_col_rr)
            ax_uncorr_list.append(ax_uncorr_para_col_rr)
            ax_corr_list.append(ax_corr_para_col_rr)
        logging.info("")

        # PLOTTING THE BACKGROUND PARALOG DISTRIBUTION(S)
        if paranome_analysis:
            for ax_uncorr in ax_uncorr_include_para:
                hist_paranome = fcPlot.plot_histogram("Whole-paranome", ax_uncorr, paranome_list, plot_bin_list, bin_width_para,
                                    max_ks_para, kde_bandwidth_modifier, weight_list=paranome_weights, log_scale=log_scale)
            for ax_corr in ax_corr_include_para:
                fcPlot.plot_histogram("Whole-paranome", ax_corr, paranome_list, plot_bin_list, bin_width_para,
                                max_ks_para, kde_bandwidth_modifier, weight_list=paranome_weights, log_scale=log_scale)

        if colinearity_analysis:
            for ax_uncorr in ax_uncorr_include_col:
                hist_anchors = fcPlot.plot_histogram("Anchor pairs", ax_uncorr, anchors_list, plot_bin_list, bin_width_para, max_ks_para,
                                    kde_bandwidth_modifier, color=fcPlot.COLOR_ANCHOR_HISTOGRAM, weight_list=anchors_weights, log_scale=log_scale,
                                    min_ks=min_ks_anchors)
            for ax_corr in ax_corr_include_col:
                fcPlot.plot_histogram("Anchor pairs", ax_corr, anchors_list, plot_bin_list, bin_width_para, max_ks_para,
                                    kde_bandwidth_modifier, color=fcPlot.COLOR_ANCHOR_HISTOGRAM, weight_list=anchors_weights, log_scale=log_scale,
                                    min_ks=min_ks_anchors)

        if reciprocal_retention_analysis:
            for ax_uncorr in ax_uncorr_include_rr:
                hist_rec_ret = fcPlot.plot_histogram("Reciprocally retained paralogs", ax_uncorr, rec_ret_list, plot_bin_list, bin_width_para,
                                    max_ks_para, kde_bandwidth_modifier, color=fcPlot.COLOR_REC_RET_HISTOGRAM, weight_list=rec_ret_weights, log_scale=log_scale)
            for ax_corr in ax_corr_include_rr:
                    fcPlot.plot_histogram("Reciprocally retained paralogs", ax_corr, rec_ret_list, plot_bin_list, bin_width_para,
                                        max_ks_para, kde_bandwidth_modifier, color=fcPlot.COLOR_REC_RET_HISTOGRAM, weight_list=rec_ret_weights, log_scale=log_scale)

        # Setting plot height based on tallest histogram among the paralog distribution(s)
        if plot_y_lim is None:
            # Set the height based on paranome distribution when this is for sure the tallest
            if paranome_analysis:
                for ax_uncorr, ax_corr in zip(ax_uncorr_include_para, ax_corr_include_para):
                    fcPlot.set_mixed_plot_height(ax_uncorr, plot_y_lim, hist_paranome)
                    fcPlot.set_mixed_plot_height(ax_corr, plot_y_lim, hist_paranome)

            # Set height based on anchor pair distributions if that's the only one in the plot
            if colinearity_analysis:
                fcPlot.set_mixed_plot_height(ax_uncorr_col, plot_y_lim, hist_anchors)
                fcPlot.set_mixed_plot_height(ax_corr_col, plot_y_lim, hist_anchors)
            
            # Set height based on reciprocally retained paralog distribution if that's the only one in the plot 
            if reciprocal_retention_analysis:
                fcPlot.set_mixed_plot_height(ax_uncorr_rr, plot_y_lim, hist_rec_ret)
                fcPlot.set_mixed_plot_height(ax_corr_rr, plot_y_lim, hist_rec_ret)

            # Set height to tallest distribution between anchor pair and reciprocally retained gene families
            if colinearity_analysis and reciprocal_retention_analysis:
                fcPlot.set_mixed_plot_height(ax_uncorr_col_rr, plot_y_lim, hist_anchors, hist_rec_ret)
                fcPlot.set_mixed_plot_height(ax_corr_col_rr, plot_y_lim, hist_anchors, hist_rec_ret)

        # PLOTTING THE ORTHOLOG DIVERGENCE LINES on the paralog distribution
        if correction_table_available:
            logging.info("Plotting ortholog divergence lines in the mixed plot")
            for ax_uncorr, ax_corr in zip(ax_uncorr_list, ax_corr_list):
                fcPlot.plot_divergences(correction_table, peak_stats, consensus_peak_for_multiple_outgroups, ax_uncorr, ax_corr, color_list, plot_correction_arrows)
            logging.info("")

        if log_scale:
            logging.info(f"Saving PDF figures of mixed plots on a log Ks axis")
        else:
            logging.info(f"Saving PDF figures of mixed plots")
        if paranome_analysis:
            fcPlot.save_mixed_plot(fig_corr_para, fig_uncorr_para, ax_corr_para, ax_uncorr_para, species, correction_table_available, paranome=paranome_analysis,
                                colinearity=False, reciprocal_retention=False,
                                filename_adjusted=_MIXED_ADJUSTED_PLOT_FILENAME.format(species, "paranome"),
                                filename_unadjusted=_MIXED_UNADJUSTED_PLOT_FILENAME.format(species, "paranome"),
                                log_scale=log_scale)

        if colinearity_analysis:
            fcPlot.save_mixed_plot(fig_corr_col, fig_uncorr_col, ax_corr_col, ax_uncorr_col, species, correction_table_available, paranome=False,
                                colinearity=colinearity_analysis, reciprocal_retention=False,
                                filename_adjusted=_MIXED_ADJUSTED_PLOT_FILENAME.format(species, "anchors"),
                                filename_unadjusted=_MIXED_UNADJUSTED_PLOT_FILENAME.format(species, "anchors"),
                                log_scale=log_scale)

        if reciprocal_retention_analysis:
            fcPlot.save_mixed_plot(fig_corr_rr, fig_uncorr_rr, ax_corr_rr, ax_uncorr_rr, species, correction_table_available, paranome=False,
                                colinearity=False, reciprocal_retention=reciprocal_retention_analysis,
                                filename_adjusted=_MIXED_ADJUSTED_PLOT_FILENAME.format(species, f"recret"),
                                filename_unadjusted=_MIXED_UNADJUSTED_PLOT_FILENAME.format(species, f"recret"),
                                log_scale=log_scale)
   
        if paranome_analysis and colinearity_analysis:
            fcPlot.save_mixed_plot(fig_corr_para_col, fig_uncorr_para_col, ax_corr_para_col, ax_uncorr_para_col, species, correction_table_available,
                                paranome=paranome_analysis, colinearity=colinearity_analysis, reciprocal_retention=False,
                                filename_adjusted=os.path.join(_OTHER_MIXED_PLOTS_SUBDIR, _MIXED_ADJUSTED_PLOT_FILENAME.format(species, "paranome_anchors")),
                                filename_unadjusted=os.path.join(_OTHER_MIXED_PLOTS_SUBDIR, _MIXED_UNADJUSTED_PLOT_FILENAME.format(species, "paranome_anchors")),
                                log_scale=log_scale)
    
        if paranome_analysis and reciprocal_retention_analysis:
            fcPlot.save_mixed_plot(fig_corr_para_rr, fig_uncorr_para_rr, ax_corr_para_rr, ax_uncorr_para_rr, species, correction_table_available, 
                                paranome=paranome_analysis, colinearity=False, reciprocal_retention=reciprocal_retention_analysis,
                                filename_adjusted=os.path.join(_OTHER_MIXED_PLOTS_SUBDIR, _MIXED_ADJUSTED_PLOT_FILENAME.format(species, f"paranome_recret")),
                                filename_unadjusted=os.path.join(_OTHER_MIXED_PLOTS_SUBDIR, _MIXED_UNADJUSTED_PLOT_FILENAME.format(species, f"paranome_recret")),
                                log_scale=log_scale)

        if colinearity_analysis and reciprocal_retention_analysis:
            fcPlot.save_mixed_plot(fig_corr_col_rr, fig_uncorr_col_rr, ax_corr_col_rr, ax_uncorr_col_rr, species, correction_table_available, paranome=False,
                                colinearity=reciprocal_retention_analysis, reciprocal_retention=reciprocal_retention_analysis,
                                filename_adjusted=os.path.join(_OTHER_MIXED_PLOTS_SUBDIR, _MIXED_ADJUSTED_PLOT_FILENAME.format(species, f"anchors_recret")),
                                filename_unadjusted=os.path.join(_OTHER_MIXED_PLOTS_SUBDIR, _MIXED_UNADJUSTED_PLOT_FILENAME.format(species, f"anchors_recret")),
                                log_scale=log_scale)

        if paranome_analysis and colinearity_analysis and reciprocal_retention_analysis:
            fcPlot.save_mixed_plot(fig_corr_para_col_rr, fig_uncorr_para_col_rr, ax_corr_para_col_rr, ax_uncorr_para_col_rr, species, correction_table_available, 
                                paranome=paranome_analysis, colinearity=reciprocal_retention_analysis, reciprocal_retention=reciprocal_retention_analysis,
                                filename_adjusted=os.path.join(_OTHER_MIXED_PLOTS_SUBDIR, _MIXED_ADJUSTED_PLOT_FILENAME.format(species, f"paranome_anchors_recret")),
                                filename_unadjusted=os.path.join(_OTHER_MIXED_PLOTS_SUBDIR, _MIXED_UNADJUSTED_PLOT_FILENAME.format(species, f"paranome_anchors_recret")),
                                log_scale=log_scale)

        # Close the figures of this pass, otherwise they all stay open in memory
        plt.close("all")

    logging.info("")
    logging.info("All done")
