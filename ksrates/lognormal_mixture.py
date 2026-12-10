import os
from pandas import read_csv, DataFrame
import matplotlib.pyplot as plt
from ksrates.utils import init_logging
import logging
import sys
from numpy import arange
import ksrates.fc_configfile as fcConf
import ksrates.fc_check_input as fcCheck
import ksrates.fc_plotting as fcPlot
import ksrates.fc_extract_ks_list as fc_extract_ks_list
import ksrates.fc_ks_database_utilities as fcKsDbUtil
import ksrates.fc_ks_database_paralog as fcKsDbPara
import ksrates.fc_lognormal_mixture as fcLMM
from ksrates.fc_plotting import COLOR_ANCHOR_HISTOGRAM, COLOR_REC_RET_HISTOGRAM
from ksrates.fc_cluster_anchors import subfolder
from ksrates.fc_rrt_correction import _ADJUSTMENT_TABLE, interpretation_adjusted_plot
from ksrates.fc_wgd import _OUTPUT_KS_FILE_PATTERN_PARA, _OUTPUT_KS_FILE_PATTERN_ANCHORS, _OUTPUT_KS_FILE_PATTERN_RR_OMCL
from ksrates.fc_lognormal_mixture import _LMM_MIXED_ADJUSTED_PLOT_FILENAME, _LMM_PARAMETERS_FILENAME_TXT

def lognormal_mixture(config_file, expert_config_file, paralog_tsv_file, anchors_ks_tsv_file, rec_ret_tsv_file, correction_table_file,
                      ignore_paranome=False, ignore_anchors=False, ignore_reciprocally_retained=False):
    # INPUT
    config = fcConf.Configuration(config_file, expert_config_file)
    init_logging(f"Lognormal mixture model on Ks distribution", config.get_logging_level())
    logging.info("Loading parameters and input files")

    paranome_analysis = config.get_paranome()
    colinearity_analysis = config.get_colinearity()
    reciprocal_retention_analysis = config.get_reciprocal_retention()

    num_gfs = config.get_num_reciprocal_retention_gfs(reciprocal_retention_analysis)
    bottom = config.use_bottom_gfs_instead_of_top(reciprocal_retention_analysis) # Use actually the BOTTOM GFs instead of the top ones (number of bottom GFs remains defined by "top" variable)
    rank_type = config.get_reciprocal_retention_rank_type(reciprocal_retention_analysis)

    # By default the pipeline uses the TOP-ranked reciprocally retained GFs.
    # However, for comparison purposes, the user might want to use the BOTTOM GFs (e.g. the bottom 2000 ones)
    if bottom == False:
        top_or_bottom = "top"
    else:
        top_or_bottom = "bottom"

    # Use these optional arguments to avoid performing LMM on a certain data type, overwriting what written in the config file;
    # This is used in paralogs_analysis.py when LMM is called as extra method and allows to fine tune what is activated and what not
    if ignore_paranome:
        paranome_analysis = False
    if ignore_anchors:
        colinearity_analysis = False
    if ignore_reciprocally_retained:
        reciprocal_retention_analysis = False

    species = config.get_species()
    latin_names = config.get_latin_names()
    latinSpecies = latin_names[species]
    species_escape_whitespace = latinSpecies.replace(' ', '\ ')
    max_ks_para = config.get_max_ks_para()
    min_ks_anchors = config.get_min_ks_anchors()
    bin_width_para = config.get_bin_width_para()
    bin_list = fcPlot.get_bins(max_ks_para, bin_width_para)
    x_max_lim = config.get_x_max_lim()
    y_lim = config.get_y_lim()  # by default it's "None"
    kde_bandwidth_modifier = config.get_kde_bandwidth_modifier()
    color_list = config.get_color_list()
    plot_correction_arrows = config.plot_correction_arrows()
    # Getting the statistical measure for how to determine the representative value of an ortholog distribution
    peak_stats = config.get_peak_stats() # default is mode (other option, median)
    ks_plots_in_log_scale = config.get_ks_plots_in_log_scale() # also draw the plots on a log Ks axis (default: no)
    # Getting the choice on how to deal with the presence of multiple corrections for the same divergent pair
    consensus_peak_for_multiple_outgroups = config.get_consensus_peak_for_multiple_outgroups()
    
    # Parameters used during the mixture modeling
    max_ks_EM = config.get_max_ks_for_mixture_model(max_ks_para) # upper Ks limit considered for the mixture model fitting
    max_EM_iterations = config.get_max_EM_iterations() # default 600
    num_EM_initializations = config.get_num_EM_initializations() # how many time k-means is performed. Default 10.
    max_num_comp = config.get_max_mixture_model_components()

    logging.info(f" - maximum EM iterations: {max_EM_iterations}")
    logging.info(f" - number of EM initializations: {num_EM_initializations}")
    logging.info(f" - maximum number of components: {max_num_comp}")
    if max_ks_EM != max_ks_para:
        logging.info(f" - Ks range considered for the mixture modeling: up to {max_ks_EM} Ks.")
    logging.info("")

    # Creating folder for secondary output files
    output_dir = os.path.join("rate_adjustment", species, subfolder)
    if not os.path.isdir(output_dir):
        logging.info(f"Creating directory [{output_dir}]")
        logging.info("")
        os.makedirs(output_dir)

    # Get correction results TSV file
    # If correction_table is (still) missing, it will be equal to empty string (""), but the script will not exit
    default_path_correction_table_file = os.path.join("rate_adjustment", f"{species}", f"{_ADJUSTMENT_TABLE.format(species)}")
    correction_table_file = fcCheck.get_argument_path(correction_table_file, default_path_correction_table_file, "Rate-adjustment table file")
    if correction_table_file == "":
        logging.warning("Rate-adjustment data are not available yet, only Ks distribution will be plotted.")
        logging.info("")
        correction_table_available = False
    else:
        with open(correction_table_file, "r") as f:
            correction_table = read_csv(f, sep="\t")
            correction_table_available = True

    use_ks_database_server = config.use_ks_database_server() # Whether to use the collective Ks database (default: no)
    ks_db_path = config.get_ks_database_server() # address file for the shared sqld-backed Ks database
    if use_ks_database_server:
        fcKsDbUtil.initialize_or_exit(ks_db_path) # fail fast if the requested database cannot be used

    # Get paralog/anchors/recret Ks data as DataFrames, either from the consolidated database first
    # (if enabled; an indexed single-row lookup that doesn't load data for any other species) or by
    # reading the corresponding wgd output TSV file. Read once per analysis type and reuse the same
    # DataFrame everywhere below (for the background histogram and for the EM fitting).
    paranome_df, anchors_df, recret_df = None, None, None
    resolution_failed = False

    if paranome_analysis:
        db_data = None
        if use_ks_database_server:
            db_data = fcKsDbPara.read_analysis_data(ks_db_path, latinSpecies, 'paranome')
        if db_data is not None:
            paranome_df = DataFrame(db_data)
        else:
            default_path_paralog_tsv_file = os.path.join("paralog_distributions", f"wgd_{species}", _OUTPUT_KS_FILE_PATTERN_PARA.format(species))
            paralog_tsv_file = fcCheck.get_argument_path(paralog_tsv_file, default_path_paralog_tsv_file, "Paralog Ks TSV file")
            if paralog_tsv_file == "":
                logging.error(f"Paralog Ks TSV file not found at default position [{default_path_paralog_tsv_file}].")
                resolution_failed = True
            else:
                with open(paralog_tsv_file, "r") as f:
                    paranome_df = read_csv(f, sep="\t")

    if colinearity_analysis:
        db_data = None
        if use_ks_database_server:
            db_data = fcKsDbPara.read_analysis_data(ks_db_path, latinSpecies, 'anchors')
        if db_data is not None:
            anchors_df = DataFrame(db_data)
        else:
            default_path_anchors_tsv_file = os.path.join("paralog_distributions", f"wgd_{species}", _OUTPUT_KS_FILE_PATTERN_ANCHORS.format(species))
            anchors_ks_tsv_file = fcCheck.get_argument_path(anchors_ks_tsv_file, default_path_anchors_tsv_file, "Anchor pair Ks TSV file")
            if anchors_ks_tsv_file == "":
                logging.error(f"Anchor pair Ks TSV file not found at default position [{default_path_anchors_tsv_file}].")
                resolution_failed = True
            else:
                with open(anchors_ks_tsv_file, "r") as f:
                    anchors_df = read_csv(f, sep="\t")

    if reciprocal_retention_analysis:
        db_data = None
        if use_ks_database_server:
            db_data = fcKsDbPara.read_analysis_data(ks_db_path, latinSpecies, 'recret')
        if db_data is not None:
            recret_df = DataFrame(db_data)
        else:
            default_path_rec_ret_tsv_file = os.path.join("paralog_distributions", f"wgd_{species}", _OUTPUT_KS_FILE_PATTERN_RR_OMCL.format(species, top_or_bottom, num_gfs))
            rec_ret_tsv_file = fcCheck.get_argument_path(rec_ret_tsv_file, default_path_rec_ret_tsv_file, "Reciprocally retained paralog Ks TSV file")
            if rec_ret_tsv_file == "":
                logging.error(f"Reciprocally retained paralog Ks TSV file not found at default position [{default_path_rec_ret_tsv_file}].")
                resolution_failed = True
            else:
                with open(rec_ret_tsv_file, "r") as f:
                    recret_df = read_csv(f, sep="\t")

    if resolution_failed:
        logging.error("Exiting")
        sys.exit(1)

    fig_para, axis_para = fcPlot.generate_mixed_plot_figure(latin_names.get(species), x_max_lim, y_lim, "corrected",
                    correction_table_available, plot_correction_arrows, paranome_data=True)
    fig_colin, axis_colin = fcPlot.generate_mixed_plot_figure(latin_names.get(species), x_max_lim, y_lim, "corrected",
                    correction_table_available, plot_correction_arrows, colinearity_data=True)
    fig_rec_ret, axis_rec_ret = fcPlot.generate_mixed_plot_figure(latin_names.get(species), x_max_lim, y_lim, "corrected",
                    correction_table_available, plot_correction_arrows, reciprocal_retention_data=True, num_gfs=num_gfs, rank_type=rank_type)

    # Same plots on a log Ks axis, if required; the y-axis limit from the config is meant for the linear plots, so it's not used
    axis_para_log, axis_colin_log, axis_rec_ret_log = None, None, None
    if ks_plots_in_log_scale:
        log_bin_list = fcPlot.get_bins(max_ks_para, bin_width_para, log_scale=True)
        fig_para_log, axis_para_log = fcPlot.generate_mixed_plot_figure(latin_names.get(species), x_max_lim, None, "corrected",
                        correction_table_available, plot_correction_arrows, paranome_data=True, log_scale=True)
        fig_colin_log, axis_colin_log = fcPlot.generate_mixed_plot_figure(latin_names.get(species), x_max_lim, None, "corrected",
                        correction_table_available, plot_correction_arrows, colinearity_data=True, log_scale=True)
        fig_rec_ret_log, axis_rec_ret_log = fcPlot.generate_mixed_plot_figure(latin_names.get(species), x_max_lim, None, "corrected",
                        correction_table_available, plot_correction_arrows, reciprocal_retention_data=True, num_gfs=num_gfs, rank_type=rank_type, log_scale=True)

    if paranome_analysis:
        parameter_table = []
        with open (os.path.join("rate_adjustment", f"{species}", subfolder, _LMM_PARAMETERS_FILENAME_TXT.format(species, "paranome")), "w+") as outfile:
            logging.info("Performing lognormal mixture model on whole-paranome Ks distribution")
            # Get paranome Ks values within the requested range and recalculate their associated weight
            paranome_list, paranome_weights = fc_extract_ks_list.ks_list_from_df(paranome_df, max_ks_para, "paralogs")
            hist_paranome = fcPlot.plot_histogram("Whole-paranome", axis_para, paranome_list, bin_list, 
                                        bin_width_para, max_ks_para, kde_bandwidth_modifier, paranome_weights, plot_kde=False)
            # Setting the plot height based on tallest histogram bin
            if y_lim is None:
                fcPlot.set_mixed_plot_height(axis_para, y_lim, hist_paranome)
            if ks_plots_in_log_scale:
                hist_paranome_log = fcPlot.plot_histogram("Whole-paranome", axis_para_log, paranome_list, log_bin_list,
                                            bin_width_para, max_ks_para, kde_bandwidth_modifier, paranome_weights, plot_kde=False, log_scale=True)
                fcPlot.set_mixed_plot_height(axis_para_log, None, hist_paranome_log)

            best_model_paranome, letter_to_peak_dict_para = fcLMM.lmm(
                    fig_para, x_max_lim, "paralogs", paranome_df, species, axis_para, (0, max_ks_EM), min_ks_anchors,
                    (1, max_num_comp), arange(-10, max_ks_EM + bin_width_para, bin_width_para), bin_width_para, max_EM_iterations, num_EM_initializations,
                    output_dir, outfile, parameter_table, "paranome", peak_stats, correction_table_available, plot_correction_arrows,
                    axis_log=axis_para_log)
        
            # Generating tabular text file with all model parameters 
            fcLMM.make_parameter_table_file(parameter_table, species, "paranome")

            if correction_table_available:
                # Printing the automatic interpretation of the rate-adjusted mixed plot according to inferred (putative) WGD peaks
                interpretation_adjusted_plot(latinSpecies, consensus_peak_for_multiple_outgroups, 
                                             letter_to_peak_dict_para, correction_table)

        
    if paranome_analysis and colinearity_analysis:
        logging.info("Done")
        logging.info("")

    if colinearity_analysis:
        parameter_table = []
        with open (os.path.join("rate_adjustment", f"{species}", subfolder, _LMM_PARAMETERS_FILENAME_TXT.format(species, "anchors")), "w+") as outfile:
            logging.info("Performing lognormal mixture model on anchor pair Ks distribution")

            # Get anchor pair Ks values within the requested range and recalculate their associated weight
            anchors_list_filtered, anchors_weights_filtered = fc_extract_ks_list.ks_list_from_df(anchors_df, max_ks_para, "anchor pairs", min_ks=min_ks_anchors)

            if len(anchors_list_filtered) == 0:
                logging.warning(f"No anchor pairs found! Maybe check your (gene) IDs between "
                                f"anchor pairs file [{_OUTPUT_KS_FILE_PATTERN_ANCHORS.format(species)}] and"
                                f"whole-paranome file [{_OUTPUT_KS_FILE_PATTERN_PARA.format(species)}]")
            hist_anchors = fcPlot.plot_histogram("Anchor pairs", axis_colin, anchors_list_filtered, bin_list, bin_width_para,
                                        max_ks_para, kde_bandwidth_modifier, anchors_weights_filtered, color=COLOR_ANCHOR_HISTOGRAM, plot_kde=False)
            # Setting the plot height based on tallest histogram bin
            if y_lim is None:
                fcPlot.set_mixed_plot_height(axis_colin, y_lim, hist_anchors)
            if ks_plots_in_log_scale:
                hist_anchors_log = fcPlot.plot_histogram("Anchor pairs", axis_colin_log, anchors_list_filtered, log_bin_list, bin_width_para,
                                            max_ks_para, kde_bandwidth_modifier, anchors_weights_filtered, color=COLOR_ANCHOR_HISTOGRAM, plot_kde=False, log_scale=True)
                fcPlot.set_mixed_plot_height(axis_colin_log, None, hist_anchors_log)

            best_model_anchors, letter_to_peak_dict_anchors = fcLMM.lmm(
                    fig_colin, x_max_lim, "anchor pairs", anchors_df, species, axis_colin, (0, max_ks_EM), min_ks_anchors,
                    (1, max_num_comp), arange(-10, max_ks_EM + bin_width_para, bin_width_para), bin_width_para, max_EM_iterations, num_EM_initializations,
                    output_dir, outfile, parameter_table, "anchors", peak_stats, correction_table_available, plot_correction_arrows,
                    axis_log=axis_colin_log)

            # Generating tabular text file with all model parameters 
            fcLMM.make_parameter_table_file(parameter_table, species, "anchors")

            if correction_table_available:
                # Printing the automatic interpretation of the rate-adjusted mixed plot according to inferred (putative) WGD peaks
                interpretation_adjusted_plot(latinSpecies, consensus_peak_for_multiple_outgroups, 
                                             letter_to_peak_dict_anchors, correction_table)

    if (paranome_analysis or colinearity_analysis) and reciprocal_retention_analysis:
        logging.info("Done")
        logging.info("")


    if reciprocal_retention_analysis:
        parameter_table = []
        with open (os.path.join("rate_adjustment", f"{species}", subfolder, _LMM_PARAMETERS_FILENAME_TXT.format(species, "recret")), "w+") as outfile:
            logging.info("Performing lognormal mixture model on reciprocally retained paralog Ks distribution")
            # Get recret Ks values within the requested range and recalculate their associated weight
            rec_ret_list, rec_ret_weights = fc_extract_ks_list.ks_list_from_df(recret_df, max_ks_para, "reciprocally retained")
            hist_rec_ret = fcPlot.plot_histogram("Reciprocally retained paralogs", axis_rec_ret, rec_ret_list, bin_list, 
                           bin_width_para, max_ks_para, kde_bandwidth_modifier, rec_ret_weights, color=COLOR_REC_RET_HISTOGRAM, plot_kde=False)
            # Setting the plot height based on tallest histogram bin
            if y_lim is None:
                fcPlot.set_mixed_plot_height(axis_rec_ret, y_lim, hist_rec_ret)
            if ks_plots_in_log_scale:
                hist_rec_ret_log = fcPlot.plot_histogram("Reciprocally retained paralogs", axis_rec_ret_log, rec_ret_list, log_bin_list,
                               bin_width_para, max_ks_para, kde_bandwidth_modifier, rec_ret_weights, color=COLOR_REC_RET_HISTOGRAM, plot_kde=False, log_scale=True)
                fcPlot.set_mixed_plot_height(axis_rec_ret_log, None, hist_rec_ret_log)

            best_model_rec_ret, letter_to_peak_dict_recret = fcLMM.lmm(
                    fig_rec_ret, x_max_lim, "reciprocally retained", recret_df, species, axis_rec_ret, (0, max_ks_EM), min_ks_anchors,
                    (1, max_num_comp), arange(-10, max_ks_EM + bin_width_para, bin_width_para), bin_width_para, max_EM_iterations, num_EM_initializations,
                    output_dir, outfile, parameter_table, "recret", peak_stats, correction_table_available, plot_correction_arrows,
                    axis_log=axis_rec_ret_log)
        
            # Generating tabular text file with all model parameters 
            fcLMM.make_parameter_table_file(parameter_table, species, "recret")

            if correction_table_available:
                # Printing the automatic interpretation of the rate-adjusted mixed plot according to inferred (putative) WGD peaks
                interpretation_adjusted_plot(latinSpecies, consensus_peak_for_multiple_outgroups, 
                                             letter_to_peak_dict_recret, correction_table)
        logging.info("Done")

    for axis in [axis_para, axis_colin, axis_rec_ret, axis_para_log, axis_colin_log, axis_rec_ret_log]:
        if axis is None:
            continue
        # PLOTTING THE ORTHOLOG DIVERGENCE LINES
        if correction_table_available:
            fcPlot.plot_adjusted_divergences(correction_table, peak_stats, consensus_peak_for_multiple_outgroups, axis, color_list, plot_correction_arrows)

    logging.info("")

    if paranome_analysis:
        fcLMM.save_lmm(fig_para, axis_para, species, best_model_paranome, "paranome", correction_table_available)
        logging.info(f"Saved PDF figure of lognormal mixture model [{_LMM_MIXED_ADJUSTED_PLOT_FILENAME.format(species, 'paranome')}]")
    if colinearity_analysis:
        fcLMM.save_lmm(fig_colin, axis_colin, species, best_model_anchors, "anchors", correction_table_available)
        logging.info(f"Saved PDF figure of lognormal mixture model [{_LMM_MIXED_ADJUSTED_PLOT_FILENAME.format(species, 'anchors')}]")
    if reciprocal_retention_analysis:
        fcLMM.save_lmm(fig_rec_ret, axis_rec_ret, species, best_model_rec_ret, f"recret", correction_table_available)
        logging.info(f"Saved PDF figure of lognormal mixture model [{_LMM_MIXED_ADJUSTED_PLOT_FILENAME.format(species, 'recret')}]")

    if ks_plots_in_log_scale:
        if paranome_analysis:
            fcLMM.save_lmm(fig_para_log, axis_para_log, species, best_model_paranome, "paranome", correction_table_available, log_scale=True)
            logging.info(f"Saved PDF figure of lognormal mixture model on a log Ks axis [{fcPlot.log_scale_filename(_LMM_MIXED_ADJUSTED_PLOT_FILENAME.format(species, 'paranome'))}]")
        if colinearity_analysis:
            fcLMM.save_lmm(fig_colin_log, axis_colin_log, species, best_model_anchors, "anchors", correction_table_available, log_scale=True)
            logging.info(f"Saved PDF figure of lognormal mixture model on a log Ks axis [{fcPlot.log_scale_filename(_LMM_MIXED_ADJUSTED_PLOT_FILENAME.format(species, 'anchors'))}]")
        if reciprocal_retention_analysis:
            fcLMM.save_lmm(fig_rec_ret_log, axis_rec_ret_log, species, best_model_rec_ret, "recret", correction_table_available, log_scale=True)
            logging.info(f"Saved PDF figure of lognormal mixture model on a log Ks axis [{fcPlot.log_scale_filename(_LMM_MIXED_ADJUSTED_PLOT_FILENAME.format(species, 'recret'))}]")

    logging.info("")
    logging.info("All done")