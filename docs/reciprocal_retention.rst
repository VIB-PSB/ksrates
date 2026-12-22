.. _`reciprocal_retention`:

Reciprocally retained gene families for plant WGMs
**************************************************

Concept
=======

As from *ksrates* v2.0.0, an additional *K*:sub:`S` analysis type called ``reciprocal_retention`` and specifically targeting plants has been introduced alongside the existing ``paranome`` and ``colinearity``.

This pipeline implements the construction of paralog *K*:sub:`S` distributions on the basis of plant gene families known to undergo preferential expansion via whole-genome duplication (WGD), rather than small-scale duplication (SSD), followed by retention in duplicate.
This "reciprocal retention" pattern is hypothesized to stem from dosage balance constraints.
By targeting gene families known to expand in this manner, the analysis aims to mitigate the noise from SSDs and accentuate the signal of WGD peaks, analogously to what achieved with the construction of anchor pair *K*:sub:`S` distributions.

A detailed explanation about the reciprocal retention pattern and the implementation of this method in *ksrates* is available in our publication (`Tasdighian et al., 2026 <https://doi.org/10.1186/s13059-026-04032-y>`__).

.. figure:: _images/mixed_palm_anchors_recret.svg
    :align: center
    :width: 800

    Figure 1: Rate-adjusted mixed paralog--ortholog *K*:sub:`S` plot for oil palm, showing anchor pair *K*:sub:`S` distribution (light gray) and reciprocally retained *K*:sub:`S` distribution (dark gray). Both distribution types reduce the SSD background and define two WGM peaks.

This method is able to provide precise and narrow peak signals for recent WGMs, and distinguishable peak signals for old WGMs (e.g. Eudicot gamma triplication), offering an additional resource in the toolbox of WGM inference.

Compared to the anchor pairs, leveraging the reciprocal retention pattern doesn't require any genome structural annotation (GFF file) and makes the search for *K*:sub:`S` values less susceptible to genome fragmentation and rearrangements. Nevertheless, since this particular expansion pattern loses its strength over long evolutionary time due to dosage balance compensation mechanisms, the inference of ancient WGMs remains challenging. Moreover, the limited pool of available reciprocally retained gene families (hundreds, up to few thousands) can produce less populated *K*:sub:`S` distributions, depending on the species.


Reciprocal retention pipeline
=============================

In `Li et al. (2016) <https://doi.org/10.1105/tpc.15.00877>`__, the analysis of a dataset of 37 angiosperm species provided 9178 core-angiosperms gene families (orthogroups); later, in `Tasdighian et al. (2017) <https://doi.org/10.1105/tpc.17.00313>`__, these gene families were ranked based on the strength of their reciprocal retention pattern, employing birth-death stochastic modeling on their gene count data.
In *ksrates*, we utilize the set of gene families spanning up to the top 2000th position in this ranking in order to collect a sufficient amount of *K*:sub:`S` values without reintroducing too much of the SSD background.

.. warning::
    It follows that this method is not applicable to taxonomic groups other than plants. Furthermore, as the set of reciprocally retained gene families has been derived solely from angiosperms, its suitability for non-angiosperm plants might also be debated.

The process of obtaining reciprocally retained gene families for the focal species involves reconstructing them from scratch using a clustering algorithm, OrthoMCLight (an optimized version of OrthoMCL v1.4, see :ref:`note_orthomcl_implementation`).
The pipeline encompasses the following steps (for comprehensive details, please consult our publication):

#. **Homology search**: execute diamond on the merged sequences from the focal species' FASTA file and the FASTA files originally used for the 37 angiosperms in Li et al. (2016); its output is parsed on the fly into the "blast parse output" (BPO) format of OrthoMCLight
#. **Gene family clustering**: execute OrthoMCLight on the BPO file
#. **Matching gene families**: match the original top 2000 gene families in the ranking to the newly generated OrthoMCLight families, based on shared gene IDs from the 37 angiosperms. Note that an original gene family may match multiple new gene families.
#. **Retaining good matches**: keep only the well-matched gene families, i.e. those introducing zero or few extra genes belonging to the 37 angiosperms;
#. **Reconstructing gene families**: in case of multiple well-matched gene families, merge them to reconstruct the top gene family
#. **Extracting focal species' genes**: discard all but the focal species' genes and retain only gene families including at least two focal genes, which is the minimum required for *K*:sub:`S` estimate

.. note ::
    If running the pipeline *outside* the container, make sure your *ksrates* :ref:`manual installation <manual_installation>` included the step downloading file ``original_angiosperm_sequences.tar.gz``.


Runtime, memory and space usage
===============================

Compared to the ``paranome`` or ``collinearity`` analyses, the ``reciprocal_retention`` pipeline requires longer runtime (several hours), larger memory usage during execution (about 40 GB) and larger writing space for temporary output files (about 30 GB).
It is therefore recommended to check the space availability on disk in advance, execute the pipeline on a computer cluster with parallelization and remove heavy temporary files after completion.

.. note::
    Users may want to initially run only the whole-paranome and anchor pairs analyses in order to obtain prompter results; the reciprocal retention analysis can be activated in a subsequent run by setting ``reciprocal_retention = yes`` in the *ksrates* configuration file.

The diamond step, taking as input tens of angiosperm FASTA files (focal species plus 37 angiosperms), generates a table of about 21 GB. This table is not written to disk: diamond's output is passed directly to the parser of OrthoMCLight, which writes it as the "blast parse output" (BPO) file (of similar size). The BPO file and the two index files OrthoMCLight makes from it can be deleted once the reciprocal retention pipeline is completed. The file location for the ``example`` dataset is ``paralog_distributions/wgd_elaeis/reciprocal_retention/orthomcl/elaeis_original_37.bpo``.

If running the original OrthoMCL v1.4 (``use_original_orthomcl_version = yes`` in the expert configuration file), the diamond table is instead written to disk (``elaeis_original_37.dmd.tsv``) and OrthoMCL parses it into a second file of the same size within the ``tmp`` subdirectory of its working directory (e.g. ``May_16/tmp/all.bpo``).

For simplicity, the deletion of most intermediate files can be automatically executed by setting ``remove_reciprocal_retention_orthomcl_files = yes`` in the expert configuration file (off by default). The OrthoMCLight orthogroups (``<species>_original_37.orthomcl.out``), the table of the matched/reconstructed gene families and the OrthoMCLight parameter logs are instead kept for inspection and to allow follow-up analyses to run with another set of reciprocally retained gene families (i.e. ``num_reciprocally_retained_gfs``) without repeating the expensive OrthoMCLight step.


.. _`note_orthomcl_implementation`:

Note on OrthoMCLight implementation
===================================

OrthoMCL v1.4 was chosen over other tools (e.g. OrthoFinder) to be consistent with the software choice made in the original publication that generated the core-angiosperm gene families (Li et al., 2016). We however make use of an edited version, called `OrthoMCLight <https://github.com/VIB-PSB/OrthoMCLight>`__, where some optimizations have reduced memory and runtime. This was achieved by changing the following:

- The ``blast_parse`` subroutine avoids loading the entire diamond table into memory and instead processes it line by line (since v1.0.0);
- Multi-threading is supported in the MCL step (since v1.0.0);
- The ortholog search collects the best hits of every gene in a single pass over the BPO file, instead of reading the file again for every species pair (since v1.1.0).

Moreover, since *ksrates* v2.5.0:

- OrthoMCLight is run in mode 4, which accepts directly the parsed table (BPO) file, saving ~21 GB of disk usage, and then runs MCL. The BPO file is made from diamond's output by the ``blast_parse`` subroutine of OrthoMCLight itself, so it has the same format as the one that mode 3 would make from a diamond table saved on disk. Up to v2.4.0, mode 3 was used, with the diamond table written to disk.
- diamond applies the 1e-5 e-value cutoff itself, so the BPO file can differ in a few hits whose e-value sits right at the cutoff. Up to v2.4.0, diamond reported hits up to its default e-value of 1e-3, and OrthoMCLight discarded those above 1e-5 while parsing the diamond table. In practice this makes a negligible difference to the orthogroups and none to the resulting reciprocally retained gene families.
- If the BPO file (or a diamond table) is found from an interrupted earlier run, it is reused instead of running diamond again.

As in earlier versions, a parsed table generated in a previous *ksrates* run can also be provided through option ``--parsed-homology-table`` when running command ``paralogs-ks``.

*ksrates* installs a fixed OrthoMCLight release (currently v1.1.0) in its container. Compatibility with the original OrthoMCL v1.4 software is supported through the expert configuration file (``use_original_orthomcl_version``). In that case mode 3 is used: OrthoMCL takes as input the diamond homology table, parses it into the BPO format and finally runs MCL.


Feedback
========

For any question or feedback concerning output, user experience and implementation of the ``reciprocal_retention`` pipeline, feel free to reach out on our GitHub `VIB-PSB/ksrates <https://github.com/VIB-PSB/ksrates>`__ repository.