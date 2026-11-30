bioBakery Workflows
===================

bioBakery workflows is a collection of workflows and tasks for executing
common microbial community analyses using standardized, validated tools
and parameters. Quality control and statistical summary reports are
automatically generated for most data types, which include 16S
amplicons, metagenomes, and metatranscriptomes. Workflows are run
directly from the command line and tasks can be imported to create your
own custom workflows. The workflows and tasks are built with
[AnADAMA2](https://github.com/biobakery/anadama2) which allows for
parallel task execution locally and in a grid compute environment.

For additional information, see the
[bioBakery workflows tutorial](https://github.com/biobakery/biobakery/wiki/biobakery_workflows).

Table of contents
  * [Getting Started](#getting-started)
    + [Requirements](#requirements)
    + [Installation](#installation)
      - [Install software](#install-software)
      - [Install databases](#install-databases)
    + [How to Run](#how-to-run)
      - [Basic Usage](#basic-usage)
      - [Data Processing Workflows](#data-processing-workflows)
      - [Visualization Workflows](#visualization-workflows)
    + [Parallelization Options](#parallelization-options)
  * [Data Processing Workflows](#data-processing-workflows-1)
    + [Whole Metagenome Shotgun (wmgx)](#whole-metagenome-shotgun-wmgx)
    + [Whole Metagenome and Metatranscriptome Shotgun (wmgx\_wmtx)](#whole-metagenome-and-metatranscriptome-shotgun-wmgx_wmtx)
    + [16S rRNA (16s)](#16s-rrna-16s)
    + [Isolate Assembly (isolate_assembly)](#isolate-assembly-isolate_assembly)
    + [Assembly (assembly)](#assembly-assembly)
  * [Visualization Workflow](#visualization-workflow-1)
    + [Visualization for Whole Metagenome Shotgun and 16S (vis)](#visualization-for-whole-metagenome-shotgun-and-16S-vis)
  * [Stats Workflow](#stats-workflow)
  * [WDL Workflow](#wdl-workflow)

------------------------------------------------------------------------

## Getting Started
------------------

### Requirements

1.  [AnADAMA2](https://github.com/biobakery/anadama2) (installed
    automatically)
2.  Python v2.7+
3.  See individual workflows and tasks for additional software
    requirements.

### Installation

#### Install software

bioBakery workflows can be installed with Conda, Docker, or pip.

To install with Conda:

    $ conda install -c biobakery biobakery_workflows
    
-   Before installing the tool, configure your channels so biobakery is
    at the top of the list.
-   This will install almost all of the dependencies for all workflows
    (ie Kneaddata, MetaPhlan2, etc.) excluding those dependencies that
    have licenses.

To install and run with Docker:

    $ docker run -it biobakery/workflows bash

-   The image will include all dependencies for all workflows (ie
    Kneaddata, MetaPhlan2, etc.) excluding those dependencies that have
    licenses.

To install with pip:

    $ pip install biobakery_workflows

-   This will only install the core software and dependencies. It will
    not install the dependencies for the workflows (ie KneadData,
    MetaPhlan2, etc.).
-   Please read the page on our wiki with details on [how to install the workflows
    plus dependencies with pip](https://github.com/biobakery/biobakery_workflows/wiki/Installing-the-workflows-with-pip).

#### Install databases

*Install automatically*

Once the software and dependencies are installed, the databases can be
installed automatically.

Run the following command to install the databases required for a
workflow:

`$ biobakery_workflows_databases --install $WORKFLOW`

-   Replace `$WORKFLOW` with the workflow name (ie wmgx, 16s,
    wmgx\_wmtx, or wmgx\_demo, isolate\_assembly).
-   The databases will be installed at
    `$HOME/biobakery_workflow_databases/` or
    `/opt/biobakery_workflow_databases/` depending on permissions.
-   To install to a custom location add the option `--location $FOLDER`.
    With this option you will also need to set the environment variable
    `$BIOBAKERY_WORKFLOWS_DATABASES` to the folder so the workflows can
    find the installed databases.
-   The database install requires some of the dependencies from the
    corresponding workflow to build and install the databases. For
    example, installing the wmgx databases requires HUMAnN, KneadData,
    StrainPhlAn and bowtie2. Please install these dependencies prior to
    installing the databases. Depending on the method used to install
    the workflows you might need to install these dependencies in
    addition to the workflow.

*Install manually*

Alternatively the databases can be installed manually and then
referenced with environment variables. The shotgun data processing
workflows require Kneaddata (human, human transcriptome, and SILVA),
HUMAnN (utility mapping, nucleotide, and protein databases), and
StrainPhlAn (reference and marker) databases while the 16s data
processing workflow requires the GreenGenes fasta, taxonomy, and usearch
formatted files.

When manually installing the databases, the following environment
variables need to be set.

-   Shotgun workflows: `KNEADDATA_DB_HUMAN_GENOME`,
    `KNEADDATA_DB_RIBOSOMAL_RNA`, `KNEADDATA_DB_HUMAN_TRANSCRIPTOME`,
    `STRAINPHLAN_DB_REFERENCE`, and `STRAINPHLAN_DB_MARKERS`.
    The recommended `KNEADDATA_DB_HUMAN_GENOME` is the KneadData hg38 + decoys
    bowtie2 database (the default `kneaddata_database --download human_genome bowtie2`
    since KneadData v0.12.5). The T2T-CHM13v2.0 database
    (`Homo_sapiens_hg39_T2T_Bowtie2_v2.0.tar.gz`) is an alternative; see the
    [KneadData readme](https://github.com/biobakery/kneaddata) for download links.
-   16s workflows: `GREEN_GENES_USEARCH_DB`, `GREEN_GENES_FASTA_DB`, and
    `GREEN_GENES_TAXONOMY_DB`.
    
### How to Run

#### Basic Usage

All workflows follow the general command format:

`$ biobakery_workflows $WORKFLOW --input $INPUT --output $OUTPUT`

For a list of all available workflows, run:

`$ biobakery_workflows --help`

For specific options for a workflow, run:

`$ biobakery_workflows $WORKFLOW --help`

#### Data Processing Workflows

The basic command to run a data processing workflow, replacing
`$WORKFLOW` with the workflow name, is:

`$ biobakery_workflows $WORKFLOW --input $INPUT_DIR --output $DATA_OUTPUT_DIR `

This command will run the workflow on the files in the input folder
(`$INPUT_DIR` to be replaced with the path to the folder containing
fastq files). It will write files to the output folder
(`$DATA_OUTPUT_DIR` to be replaced with the folder to write output
files).

#### Visualization Workflow

A single visualization workflow exists that can be used for any data processing
workflow. The basic command to run a visualization workflow, replacing
`$WORKFLOW_VIS` with the visualization workflow name, is:

`$ biobakery_workflows $WORKFLOW_VIS --input $DATA_OUTPUT_DIR --project-name $PROJECT --output $OUTPUT_DIR `

The input folder (`$DATA_OUTPUT_DIR` to be replaced with the path to the
folder) in this command this is a subset of the output folder from the data processing
workflow; Run the workflow with the option `--help` to determine which files are required
and which are optional to run the workflow. The folder (`$OUTPUT_DIR` to be replaced with the path to the
output folder) will contain the output files from the visualization
workflow. The project name should replace `$PROJECT` in the command so
the report can include the name.

### Parallelization Options

When running any workflow you can add the following command line options
to make use of existing computing resources:

-   `--local-jobs <1>` : Run multiple tasks locally in parallel. Provide
    the max number of tasks to run at once. The default is one task
    running at a time.
-   `--grid-jobs <0>` : Run multiple tasks on a grid in parallel.
    Provide the max number of grid jobs to run at once. The default is
    zero tasks are submitted to a grid resulting in all tasks running
    locally.
-   `--grid <slurm>` : Set the grid available on your machine. This will
    default to the grid found on the machine with options of slurm and
    sge.
-   `--partition <serial_requeue>` : Jobs will be submitted to the
    partition selected. The default partition selected is based on the
    default grid.

For additional workflow options, see the
[AnADAMA2](https://github.com/biobakery/anadama2) user manual.

------------------------------------------------------------------------

## Data Processing Workflows
-------------------------

bioBakery workflows includes a collection of workflows for shotgun
sequences and 16s data processing. Most workflows can be run on the
command line with the following syntax:

`$ biobakery_workflows $WORKFLOW --input $INPUT --output $OUTPUT`

See the section on
[parallelization options](https://github.com/biobakery/biobakery_workflows#parallelization-options)
to optimize the workflow run based on your computing resources.

### Whole Metagenome Shotgun (wmgx)

![](https://github.com/biobakery/biobakery_workflows/blob/master/images/wms_workflow.png)

**Super Tasks**

1.  [Quality control]
2.  [Taxonomic profiling]
3.  [Functional profiling]
4.  Strain profiling
5.  Assembly (not run by default)

**Requirements**

1.  [KneadData](https://github.com/biobakery/kneaddata) (v0.12.0+; v0.12.5+ recommended)
    1.  Install with: `$ conda install -c biobakery kneaddata` OR
        `$ pip install kneaddata`
2.  [MetaPhlAn](https://github.com/biobakery/metaphlan)
    1.  Install with: `$ conda install -c bioconda metaphlan`
3.  [HUMAnN](https://github.com/biobakery/humann)
    1.  Install with: `$ conda install -c biobakery humann` OR
        `$ pip install humann`
4.  [StrainPhlAN](http://segatalab.cibio.unitn.it/tools/strainphlan/)
    1.  Install with: `$ conda install -c bioconda strainphlan`
5.  [Prokka](https://github.com/tseemann/prokka) (Only required if
    running in assembly mode)
6.  [MegaHit](https://github.com/voutcn/megahit) (Only required if
    running in assembly mode)
7.  [seqtk](https://github.com/lh3/seqtk) (Only required if running in
    assembly mode)

**Inputs**

1.  A set of fastq (or fastq.gz) files (single-end or paired-end). The
    files are expected to be named
    `$SAMPLE.fastq.gz`,`$SAMPLE.R1.fastq.gz`, or `$SAMPLE.R2.fastq.gz`
    where `$SAMPLE` is the sample name or identifier corresponding to
    the sequences. `$SAMPLE` can contain any characters except spaces or
    periods.

The workflow will detect if paired-end files are present. By default the
workflow identifies paired end reads based on file names containing
".R1" and ".R2" strings. If your paired end reads have different
identifiers, use the option `--pair-identifier .R1` to provide the
identifier string for the first file in the set of pairs.

The workflow by default expects input files with the extension
"fastq.gz". If your files are not gzipped, run with the option
`--input-extension fastq`.

**To run the workflow**

-   `$ biobakery_workflows wmgx --input $INPUT --output $OUTPUT `
-   In the command replace `$INPUT` with the path to the folder
    containing your fastq input files and `$OUTPUT` with the path to the
    folder to write output files.
-   See the section on
    [parallelization options](https://github.com/biobakery/biobakery_workflows#parallelization-options)
    to optimize the workflow run based on your computing resources.
-   The workflow runs with the default settings for all main tool
    subtasks. These settings will work for most data sets. However, if
    you need to customize your workflow settings for the KneadData and
    StrainPhlAn subtasks please read the documentation for each tool to
    determine the optimum settings. Then apply these settings by using
    options for each tool. For example, `--qc-options="$OPTIONS"` will
    modify the default settings when running the KneadData subtask and
    `--strain-profiling-options="$OPTIONS"` will modify the options when
    running the StrainPhlAn subtask (replacing the `$OPTIONS` in each
    with your selected settings).
-   Add the option `--run-assembly` to add the tasks to run assembly.

**To run a demo**

-   Single-end
    -   `$ biobakery_workflows wmgx --input examples/wmgx/single/ --output workflow_output `
-   Paired-end
    -   `$ biobakery_workflows wmgx --input examples/wmgx/paired/ --output workflow_output `
-   Demo input files can be found in the biobakery\_workflow source
    `examples` folder.

### Whole Metagenome and Metatranscriptome Shotgun (wmgx\_wmtx)

![](https://github.com/biobakery/biobakery_workflows/blob/master/images/4071512812-wms_wtx_workflow.jpg)

**Super Tasks**

1.  [Quality control]
2.  [Taxonomic profiling]
3.  [Functional profiling]
4.  Strain profiling

**Requirements**

1.  [KneadData](https://github.com/biobakery/kneaddata) (v0.12.0+; v0.12.5+ recommended)
    1.  Install with: `$ conda install -c biobakery kneaddata` OR
        `$ pip install kneaddata`
2.  [MetaPhlAn](https://github.com/biobakery/metaphlan)
    1.  Install with: `$ conda install -c bioconda metaphlan`
3.  [HUMAnN](https://github.com/biobakery/humann)
    1.  Install with: `$ conda install -c biobakery humann` OR
        `$ pip install humann`
4.  [StrainPhlAN](http://segatalab.cibio.unitn.it/tools/strainphlan/)
    1.  Install with: `$ conda install -c bioconda strainphlan`

**Inputs**

1.  Two sets of fastq (or fastq.gz) files (single-end or paired-end).
    One set is of whole metagenome shotgun data and the other is whole
    metatranscriptome shotgun data. The files are expected to be named
    `$SAMPLE.fastq.gz`,`$SAMPLE.R1.fastq.gz`, or `$SAMPLE.R2.fastq.gz`
    where `$SAMPLE` is the sample name or identifier corresponding to
    the sequences. `$SAMPLE` can contain any characters except spaces or
    periods.
2.  Optionally, provide a mapping file. This file will have two columns
    and be tab delimited. The first column is the sample names for the
    metatranscriptomes and the second is the corresponding metagenome
    sample. See the demo mapping file for an example.

The workflow will detect if paired-end files are present. By default the
workflow identifies paired end reads based on file names containing
".R1" and ".R2" strings. If your paired end reads have different
identifiers, use the option `--pair-identifier .R1` to provide the
identifier string for the first file in the set of pairs.

The workflow by default expects input files with the extension
"fastq.gz". If your files are not gzipped, run with the option
`--input-extension fastq`.

**To run the workflow**

-   `$ biobakery_workflows wmgx_wmtx --input-metagenome $INPUT_WMS --input-metatranscriptome $INPUT_WTS --input-mapping $INPUT_MAPPING --output $OUTPUT `
-   In the command replace `$INPUT_WMS` with the path to the folder
    containing your whole metagenome shotgun fastq.gz input files,
    `$INPUT_WTS` with the path to the folder containing your whole
    metatranscriptome shotgun fastq.gz input files, and `$OUTPUT` with
    the path to the folder to write output files. Replace
    `$INPUT_MAPPING` with your file of mapping between the metagenome
    and metatranscriptome samples.
-   See the section on
    [parallelization options](https://github.com/biobakery/biobakery_workflows#parallelization-options)
    to optimize the workflow run based on your computing resources.
-   The workflow runs with the default settings for all main tool
    subtasks. These settings will work for most data sets. However, if
    you need to customize your workflow settings for the KneadData
    subtasks please read the documentation for KneadData to determine
    the optimum settings. Then apply these settings by using the option
    `--qc-options="$OPTIONS"`.

**To run a demo**

-   `$ biobakery_workflows wmgx_wmtx --input-metagenome examples/wmgx_wmtx/wms/ --input-metatranscriptome examples/wmgx_wmtx/wts/ --input-mapping examples/wmgx_wmtx/mapping.tsv --output workflow_output `
-   Demo input files can be found in the biobakery\_workflow source
    `examples` folder.

### 16S rRNA (16s)

The 16s workflow has two methods that can be used: UPARSE (with either
USEARCH or VSEARCH (default)) and DADA2. All methods perform quality
control and generate taxonomic tables.

**Workflow diagrams**

![](https://github.com/biobakery/biobakery_workflows/blob/master/images/1618113365-16s_workflow_with_fasttree_merge_truncate_filter.jpg)
 
![](https://github.com/biobakery/biobakery_workflows/blob/master/images/4005903235-DADA2Workflow_75percent.jpg)
 
**Super Tasks**

1.  Demultiplex (only for raw reads)
2.  Merge Samples and Rename
3.  Quality Control (Learn Error Rates for DADA2 method)
4.  Taxonomic Profiling
5.  Functional Profiling (with PICRUSt v1 or v2; v2 requires python3)

**Requirements**

1.  [Vsearch](https://github.com/torognes/vsearch)
2.  [Usearch](http://www.drive5.com/usearch/) (v9.0.2132) (Not required
    for DADA2 or VSEARCH method)
3.  [PICRUSt v1.1 (or v2)](http://picrust.github.io/picrust/)
    1.  Install with: `$ conda install -c bioconda picrust`
    2.  OR Install with: `$ conda install -c bioconda picrust2`
4.  [BIOM v2](http://biom-format.org/) (Not required for DADA2 method)
    1.  Install with: `$ pip install biom-format`
5.  [Clustal Omega](http://www.ebi.ac.uk/Tools/msa/clustalo/)
    1.  Install with: `$ conda install -c bioconda clustal-omega`
6.  [EA-Utils](https://expressionanalysis.github.io/ea-utils/) (Only
    required for raw reads)
    1.  Install with: `$ conda install -c bioconda ea-utils`
7.  [FastTree](http://www.microbesonline.org/fasttree/)
    1.  Install with: `$ conda install -c bioconda fasttree`
8.  R and the following packages: dada2, gridExtra, tools, ggplot2,
    seqinr (Only required for DADA2 method)
    1.  Follow the
        [DADA2 install directions](https://benjjneb.github.io/dada2/dada-installation.html)
9. [FIGARO](https://github.com/Zymo-Research/figaro) (Only required if using FIGARO to estimate truncation lengths for DADA2)

**Inputs**

1.  A set of fastq (or fastq.gz) files (single-end or paired-end; only
    pair-end for DADA2) raw or demultiplexed. If the files are
    demultiplexed, the files are expected to be named
    `$SAMPLE.fastq.gz`,`$SAMPLE_R1_001.fastq.gz`, or
    `$SAMPLE_R2_001.fastq.gz` where `$SAMPLE` is the sample name or
    identifier corresponding to the sequences. `$SAMPLE` can contain any
    characters except spaces or periods.
2.  A barcode file (only required for raw reads).

The workflow will detect if paired-end files are present. By default the
workflow identifies paired end reads based on file names containing
"\_R1\_001" and "\_R2\_001" strings. If your paired end reads have
different identifiers, use the option `--pair-identifier .R1.` to
provide the identifier string for the first file in the set of pairs.

The workflow by default expects input files with the extension
"fastq.gz". If your files are not gzipped, run with the option
`--input-extension fastq`.

**To run the workflow**

-   `$ biobakery_workflows 16s --input $INPUT --output $OUTPUT `
-   In the command replace `$INPUT` with the path to the folder
    containing your fastq input files and `$OUTPUT` with the path to the
    folder to write output files.
-   By default the workflow implements the UPARSE workflow using VSEARCH
    plus additional tasks. To run with USEARCH as the executable add the
    option `--method dada2`.
-   See the section on
    [parallelization options](https://github.com/biobakery/biobakery_workflows#parallelization-options)
    to optimize the workflow run based on your computing resources.
-   The workflow runs with default settings for the subtasks. Depending
    on the lengths of your reads you might want to change the setting
    `--trunc-len-max 200`, if running the VSEARCH/USEARCH method, to a
    smaller value. Reading through the maxee table will help to
    determine the length to use for trimming based on the joined reads
    and their quality scores. For other default settings, please run the
    workflow with the `--help` option. All of the other settings will
    work for most data sets. If there are any you would like to change,
    please review the usearch documentation to determine the optimal
    settings.
-   Add the option `--method dada2` to run the DADA2 method instead of
    VSEARCH.
-   Add the option `--amplicon-length <N>` to run FIGARO to estimate truncation
    lengths when running with the DADA2 method.

### Isolate Assembly (isolate_assembly)

This workflow will assemble and annotate sequenced microbial isolate
genomes. It runs the raw sequences through quality control, assembly
(with SPAdes), annotation (with Prokka), functional annotation, quality
assessment, and then creates a final annotated contig file.

**Workflow diagram**

![](https://github.com/biobakery/biobakery_workflows/blob/master/images/2782656604-isolate_workflow.jpg)

**Super Tasks**

1.  Quality control
2.  Assembly
3.  Annotation
4.  Functional annotation
5.  Quality assessment

**Requirements**

1.  [KneadData](https://github.com/biobakery/kneaddata) (v0.12.0+; v0.12.5+ recommended)
    1.  Install with: `$ conda install -c biobakery kneaddata` OR
        `$ pip install kneaddata`
2.  [SPAdes](http://cab.spbu.ru/software/spades/)
    1.  Install with: `$ conda install -c bioconda spades`
3.  [Prokka](https://github.com/tseemann/prokka)
    1.  Install with: `$ conda install -c bioconda prokka`
4.  [Quast](http://quast.sourceforge.net/quast)
    1.  Install with: `$ conda install -c bioconda quast`
5.  [CheckM](https://ecogenomics.github.io/CheckM/) (plus databases)
6.  [run\_DBcan](https://github.com/linnabrown/run_dbcan) (plus
    databases) 
7.  [Emapper](https://github.com/jhcepas/eggnog-mapper) (version 2+)
    (databases installed with biobakery utility,
    biobakery\_workflows\_databases)

**Inputs**

1.  A set of fastq (or fastq.gz) files (single-end or paired-end) raw.
    This workflow does not allow for multiplexed files as input. The
    files are expected to be named
    `$SAMPLE.fastq.gz`,`$SAMPLE_R1_001.fastq.gz`, or
    `$SAMPLE_R2_001.fastq.gz` where `$SAMPLE` is the sample name or
    identifier corresponding to the sequences. `$SAMPLE` can contain any
    characters except spaces or periods.

The workflow will detect if paired-end files are present. By default the
workflow identifies paired end reads based on file names containing
"\_R1\_001" and "\_R2\_001" strings. If your paired end reads have
different identifiers, use the option `--pair-identifier .R1.` to
provide the identifier string for the first file in the set of pairs.

**To run the workflow**

-   `$ biobakery_workflows isolate_assembly --input $INPUT --species-name $SPECIES --output $OUTPUT `
-   In the command replace `$INPUT` with the path to the folder
    containing your fastq input files, `$SPECIES` with the name of the
    isolate sequenced and `$OUTPUT` with the path to the folder to write
    output files. The `$SPECIES` input string is used as the basename of
    the contig files.
-   See the section on
    [parallelization options](https://github.com/biobakery/biobakery_workflows#parallelization-options)
    to optimize the workflow run based on your computing resources.

### Assembly (assembly)

This workflow assembles metagenomes into metagenome-assembled genomes
(MAGs) and clusters them into species-level genome bins (SGBs). It was
previously distributed on its own branch as the `sgb_pipeline` workflow.
Reads are assembled with MEGAHIT, contigs are binned with MetaBAT 2, bin
quality is assessed with CheckM2, bins are placed taxonomically with
PhyloPhlAn, and the retained MAGs are clustered into SGBs with Mash and
FastANI. The final output is a merged taxonomy and abundance profile.

**Super Tasks**

1.  Assembly
2.  Read alignment and contig depth calculation
3.  Binning
4.  Abundance estimation
5.  Quality assessment
6.  Taxonomic placement
7.  SGB clustering

**Requirements**

1.  [MEGAHIT](https://github.com/voutcn/megahit)
    1.  Install with: `$ conda install -c bioconda megahit`
2.  [Bowtie2](https://bowtie-bio.sourceforge.net/bowtie2/)
    1.  Install with: `$ conda install -c bioconda bowtie2`
3.  [SAMtools](http://www.htslib.org/)
    1.  Install with: `$ conda install -c bioconda samtools`
4.  [MetaBAT 2](https://bitbucket.org/berkeleylab/metabat) (provides
    `metabat2` and `jgi_summarize_bam_contig_depths`)
    1.  Install with: `$ conda install -c bioconda metabat2`
5.  [CheckM2](https://github.com/chklovski/CheckM2) (plus database)
    1.  Install with: `$ conda install -c bioconda checkm2`
    2.  Requires [DIAMOND](https://github.com/bbuchfink/diamond) and
        [Prodigal](https://github.com/hyattpd/Prodigal)
6.  [PhyloPhlAn](https://github.com/biobakery/phylophlan) v3.2+ (plus
    database)
    1.  Install with: `$ conda install -c bioconda phylophlan`
7.  [Mash](https://github.com/marbl/Mash)
    1.  Install with: `$ conda install -c bioconda mash`
8.  [FastANI](https://github.com/ParBLiSS/FastANI)
    1.  Install with: `$ conda install -c bioconda fastani`
9.  [assembly-stats](https://github.com/sanger-pathogens/assembly-stats)
    (used to compute the N50 of each MAG)
    1.  Install with: `$ conda install -c bioconda assembly-stats`
10. R plus the packages `data.table`, `docopt`, `doParallel`, `dplyr`,
    `stringr`, `tibble` and `tidyr`
11. Python plus the packages `biopython`, `numpy`, `pandas`, `scipy`,
    `scikit-learn`, `lightgbm`, `keras`/`tensorflow`, `multiprocess`,
    `tqdm` and `requests` (the CheckM2 model requires the
    `keras`/`tensorflow` stack)

*A note on the PhyloPhlAn executable*: in PhyloPhlAn v3.2 and later the
`phylophlan_metagenomic` program was renamed. This workflow calls
`phylophlan_assign_sgbs_legacy`, which is the same program under its new
name and accepts the same options. If you are running PhyloPhlAn v3.0.x
the equivalent executable is named `phylophlan_metagenomic`.

*Install everything with conda*

    $ conda create -n biobakery_assembly -c conda-forge -c bioconda \
        megahit bowtie2 samtools metabat2 checkm2 phylophlan mash fastani \
        assembly-stats diamond prodigal r-base r-data.table r-docopt r-doparallel \
        r-dplyr r-stringr r-tibble r-tidyr
    $ conda activate biobakery_assembly

*Install without conda*

Each tool can also be installed manually, which avoids pulling a second
Python and R stack into your environment. MEGAHIT, Bowtie2, SAMtools and
Mash are commonly already available. For the rest:

-   MetaBAT 2: build from source with CMake against Boost (1.55+) and
    zlib. Note that its `src/CMakeLists.txt` sets
    `Boost_USE_STATIC_LIBS ON`; if only shared Boost libraries are
    available, set it to `OFF` before configuring.
-   FastANI, DIAMOND and Prodigal: download the released Linux binaries
    and place them on your `$PATH`. On systems with glibc older than
    2.29, use FastANI v1.33 rather than v1.34.
-   assembly-stats: build from source with CMake
    (`https://github.com/sanger-pathogens/assembly-stats`).
-   CheckM2 and PhyloPhlAn: install with
    `$ pip install checkm2 phylophlan`. Pin `scikit-learn` to the version
    CheckM2's bundled model was trained with (1.6.1 for CheckM2 v1.1.0);
    a newer scikit-learn only emits an `InconsistentVersionWarning` while
    still producing results, so a mismatch can pass unnoticed.
-   R packages: `> install.packages(c("data.table", "docopt", "doParallel", "dplyr", "stringr", "tibble", "tidyr"))`

**Databases**

Two databases are required, unless the workflow is run with
`--skip-placement`, which only needs the CheckM2 database.

To install the CheckM2 database:

    $ checkm2 database --download --path $DATABASES/checkm2/
    $ export CHECKM_DATA_PATH=$DATABASES/checkm2/
    $ export CHECKM2DB=$DATABASES/checkm2/CheckM2_database/uniref100.KO.1.dmnd

-   Both variables are needed. The workflow checks that
    `$CHECKM_DATA_PATH` is set, while `checkm2` itself reads
    `$CHECKM2DB`, which must point at the `.dmnd` file rather than the
    folder containing it.

To install the PhyloPhlAn SGB database (about 20 GB):

    $ mkdir -p $DATABASES/phylophlan tmp_input && touch tmp_input/tmp.fa
    $ phylophlan_assign_sgbs_legacy -d SGB.Jul20 --database_folder $DATABASES/phylophlan/ -i tmp_input/
    $ rm -r tmp_input
    $ export PHYLOPHLAN_PATH=$DATABASES/phylophlan/

-   PhyloPhlAn re-verifies the database on *every* invocation: it md5-hashes
    the 20 GB `SGB.Jul20.tar` in 4 KB chunks before it checks whether the
    database is already extracted. On a network filesystem that costs roughly
    16 minutes per sample, per run. The tar cannot simply be deleted, because
    the check exits when it is missing. Once the database is extracted, the
    cost can be removed by replacing the tar with a small placeholder and
    regenerating `SGB.Jul20.md5` to match it; the untar and decompress steps
    are then skipped because the extracted folder already exists. Deleting the
    `*.msh.bz2` files, which are redundant once decompressed, reclaims a
    further 20 GB.
-   Even so, the mash step still reads all 43 GB of `.msh` sketches for each
    sample. Put this database on fast local storage rather than a shared
    network filesystem if you intend to run many samples.
-   PhyloPhlAn has no dedicated download command, so it is run once
    against an empty input folder purely to trigger the download.

**Inputs**

1.  A set of fastq (or fastq.gz) files. These are expected to be quality
    controlled already, for example with the output of KneadData or of
    the wmgx workflow. The files may be single-end, paired-end, or
    interleaved ("concatenated").

Use `--paired` to select the input type (`unpaired`, `paired` or
`concatenated`) and `--input-extension` to set the file extension
(`fastq`, `fastq.gz`, `fq` or `fq.gz`). For paired inputs the default
`--pair-identifier kneaddata_default` looks for the `_paired_1`,
`_paired_2`, `_unmatched_1` and `_unmatched_2` files that KneadData
produces; supply for example `--pair-identifier _R1` if your files use a
different convention.

**To run the workflow**

-   `$ biobakery_workflows assembly --input $INPUT --output $OUTPUT`
-   In the command replace `$INPUT` with the path to the folder
    containing your fastq input files and `$OUTPUT` with the path to the
    folder to write output files.
-   See the section on
    [parallelization options](https://github.com/biobakery/biobakery_workflows#parallelization-options)
    to optimize the workflow run based on your computing resources.

For example, to run on paired-end reads and estimate abundance from the
MAGs generated for each sample:

    $ biobakery_workflows assembly --input $INPUT --output $OUTPUT \
        --paired paired --pair-identifier _R1 --input-extension fastq.gz \
        --abundance-type by_sample --cores 8 --local-jobs 8 \
        --remove-intermediate-output

To skip taxonomic placement and SGB clustering, which stops the workflow
after the CheckM2 steps and requires only the CheckM2 database:

    $ biobakery_workflows assembly --input $INPUT --output $OUTPUT \
        --paired unpaired --skip-placement --local-jobs 12

To reuse contigs that have already been assembled, place them at
`$OUTPUT/assembly/main/$SAMPLE/$SAMPLE.contigs.fa` and add
`--skip-contigs`.

**Selected options**

-   `--abundance-type` : estimate abundance by aligning reads against
    only the MAGs from that sample (`by_sample`, the default) or against
    every MAG generated in the run (`by_dataset`).
-   `--completeness` / `--contamination` : the CheckM2 thresholds used to
    decide which bins are retained (defaults 50 and 10).
-   `--min-contig-length` : passed to both MEGAHIT and MetaBAT 2
    (default 2500).
-   `--skip-placement` : stop after the CheckM2 steps.
-   `--skip-contigs` : reuse existing contigs instead of running MEGAHIT.
-   `--gc-length-stats` : also compute GC content and length statistics
    per bin.
-   `--remove-intermediate-output` : delete the scratch folder when the
    run completes.
-   `--megahit-options`, `--metabat-options`, `--checkm-coverage-options`,
    `--checkm-predict-options`, `--phylophlan-metagenomic-options` and
    `--mash-sketch-options` : pass additional options straight through to
    the underlying tool, as a quoted string.

**Outputs**

-   `$OUTPUT/final_profile_$ABUNDANCE_TYPE.tsv` : the merged taxonomy and
    abundance profile across all samples.
-   `$OUTPUT/main/bins/` : the MAGs produced for each sample.
-   `$OUTPUT/main/checkm/qa/checkm_qa_and_n50.tsv` : bin quality and N50
    statistics.
-   `$OUTPUT/main/phylophlan/phylophlan_relab.tsv` : the taxonomic
    assignment for each MAG.
-   `$OUTPUT/main/sgbs/sgbs/SGB_info.tsv` : the SGB each retained MAG was
    assigned to.


Visualization Workflows
-----------------------

bioBakery workflows includes a single universal visualization workflow for
shotgun sequences and 16s data. The workflow can be run on the command
line with the following syntax:

`$ biobakery_workflows vis --input $INPUT --project-name $PROJECT --output $OUTPUT`

A subset of files from the `$OUTPUT` folder of a data processing workflow can be used in the
`$INPUT` folder to the visualization workflow. For
detailed information on the input files required for the visualization
workflow, see the help message for the workflow by running the command:

`$ biobakery_workflows vis --help`

### Visualization for Whole Metagenome Shotgun and 16S (vis)

This workflow generates a document of tables, bar plots, a PCoA plot,
scatter plots, and heatmaps using the output of the wmgx or 16S workflows as
input.

**Requirements**

1.  [Pweave](http://mpastell.com/pweave) (installed automatically)
2.  [NumPy and SciPy](https://docs.scipy.org)
    1.  Install with: `$ pip install numpy ` AND `$ pip install scipy `
3.  [Matplotlib](http://matplotlib.org/)
    1.  Install with: `$ pip install matplotlib `
4.  [LaTeX](https://www.latex-project.org/)
5.  [Pandoc](http://pandoc.org/) (&lt;version2 required)
    1.  Install with: `$ conda install pandoc `
6.  [Hclust2](https://bitbucket.org/nsegata/hclust2)
    1.  Install with: `$ conda install -c biobakery hclust2 `
7.  [R](https://www.r-project.org/) with the
    [vegan](https://cran.r-project.org/web/packages/vegan/index.html)
    package

**Inputs**

1.  An input folder containing the final products from the wmgx or 16S data
    workflow.
    1.  OPTIONAL: A file of the KneadData read counts for the wmgx samples (single
        or paired end).
    2.  A file of the merged taxonomic profile or closed reference OTU table or ASV table.
    3.  OPTIONAL: A file of the merged pathway abundances (normalized).
    4.  OPTIONAL: A file of the HUMAnN alignment counts.
    5.  OPTIONAL: A file of the HUMAnN feature counts.
    6.  OPTIONAL: A file of the read counts per sample (including total reads,
        classified, and unclassified).
    7.  OPTIONAL: A file of the eestats for all samples.
    8.  The log file from the corresponding data processing workflow.
2.  The project name (Optional).
3.  Introduction text (Optional).
4.  The report format (Options: pdf/html, pdf is default).

**Outputs**

1.  A pdf (or html) report.
2.  A directory of figures included in the report.
    1.  Quality control section
        1.  Paired end read count table and barchart
        2.  Orphan read count table and barchart
        3.  Microbial read proportion table
    2.  Taxonomy section
        1.  Species count table
        2.  Ordination (PCoA)
        3.  Heatmap of top species abundances
        4.  Stacked barplot of top species abundances
    3.  Functional profiling section
        1.  Pathway abundance
            1.  Top pathways by abundance (heatmap and table)
            2.  Top pathways by variance (heatmap and table) \#\#
                Feature counts section
        2.  Scatter plot of the aligned reads (nucleotide/translated)
        3.  Scatter plot of the gene families counts
            (nucleotide/translated)
        4.  Scatter plot of the ECs counts (nucleotide/translated)
        5.  Scatter plot of the pathway counts (nucleotide/translated)
3.  A directory of read count tables
4.  A zip archive containing the pdf (or html) report, figures, and data
    files

**To run the workflow**

-   `$ biobakery_workflows vis --input $INPUT --project-name $PROJECT --output $OUTPUT `
-   In the command replace `$INPUT` with a folder containing files from the output folder created by
    running the wmgx or 16S data processing workflow, `$PROJECT` with the name
    of the project, and `$OUTPUT` with the path to the folder to write
    output files.

# Stats workflow

The stats workflow takes as input feature tables generated from the wmgx or 16s workflows. It can also be used with any tab-delimited feature table.

`$ biobakery_workflows stats --input $INPUT --input-metadata $INPUT_METADATA --output $OUTPUT --project-name $PROJECT`

**Requirements**

1. MaAsLin2
2. HUMAnN (for pathways barcharts stratified by species)
3. HAllA
4. R plus vegan, ggplot2, optparse, gridExtra, permute, reshape2, RColorBrewer, cowplot, plyr, ade4, viridis

**Inputs**

The workflow requires five arguments and allows for seventeen optional arguments.

Workflow arguments can be provided on the command line or with an optional config file using the AnADAMA2 built-in option "--config <FILE>".

*Required*
1. INPUT: The folder containing the input data files. 

    * Can be txt, tsv or biom (also compressed okay, like PICRUSt2 outputs)
    * Looks for taxonomic profile, pathway abundance, ec abundance, etc.
    * Can identify filetype based on contents.
    * Works with wmgx and 16s input files.
    * Data file can have the samples as rows or columns.

2. INPUT_METADATA: The metadata file for input.

    * File can have the samples as rows or columns.

3. OUTPUT: The folder to write the output files. 

4. PROJECT: The name of the project (string for the report header).


*Optional*

1. Transform: Used with MaAsLin2.
2. Longitudinal: Set if the study is longitudinal (default is univariate/multivariate).
3. Fixed effects: Used to generate the model (MaAsLin2 and beta diversity).
4. Multivariate fixed effects: Used to generate the model (MaAsLin2 and beta diversity). These variables are listed first in the beta diversity covariate equation.
5. Random effects: Used to generate the model (MaAsLin2).
6. Bypass Maaslin: Skip running MaAsLin2 on all input files.
7. Permutations: Total number of permutations to apply with the permanova (default=4999). (Only for longitudinal studies)
8. Static covariates: Metadata variable names. (Only for longitudinal studies)
9. Scale: The scale to apply to the permanova. (Only for longitudinal studies)
10. Min abundance: Min filtering value (default 0.0001)
11. Min prevalence: Min filtering value (default 0.1)
12. Max missing: Max percentage of values for a metadata variable that are missing (default 20%)
13. Format: Format for the report (html or pdf)
14. Top pathways: Max number of pathways to display for stratified abundance plots.
15. Metadata categorical: Names of metadata variables that are categorical. (Only for stratified pathways plots)
16. Metadata continuous: Names of the metadata variables that are continuous. (Only for stratified pathways plots)
17. Metadata exclude: Exclude these variables from the metadata. (Only for stratified pathways plots)
18. Introduction text: The text written to the beginning of the report.

**Workflow steps**

1. Identify data file types.

    * Reads through the start of all tsv/txt and biom files in the input folder to find taxonomic profiles, pathway abundances, ec abundances, etc (with files of unknown referenced in the report with their name).
    * Looks for files of those types for both wmgx and 16s.
    * Requires at least one taxonomic profile.

2. Determine the study type based on the input data files (ie. wmgx or 16s).
3. If biom files are provided, convert biom files to tsv.
4. Checks for sample names in feature tables that are not included in metadata file. Throws an error to request the user add the sample names to the metadata file.
5. Create feature tables for all input files. These files are compatible with all downstream processing tasks (ie maaslin2, humann_barplots).
6. Run mantel tests compairing all data files input.
7. If pathway abundance files are provided, generate stratified pathways plots.

    * For the top N pathways (based on significant results from maaslin2), generate plot for each categorical metadata variable.

8. If longitudinal, run the permanova script.
9. If not longitudinal, run the beta diversity script to generate stacked barplots of R-squared and P Values for adonis run on each metadata variable and again on all variables.
10. Run MaAsLin2 on all input files.
11. Run HAllA on all input files (minus gene families due to size).
12. Create a report with figures.

**Run a demo**

Using the HMP2 (IBDMDB) merged data files provided by the project, run the stats workflow to generate a report.

`$ biobakery_workflows stats --input HMP2_data/ --input-metadata HMP2_metadata.tsv --fixed-effects="diagnosis,dysbiosisnonIBD,dysbiosisUC,dysbiosisCD,antibiotics,age" --random-effects="site,subject" --project-name HMP2 --output HMP2_stats_output --longitudinal  --static-covariates="age" --permutations 10 --maaslin-options="reference='diagnosis,nonIBD'"`

The files in the input folder are the taxonomic profile, pathway abundance, and ec abundance. Fixed and random effect variables are specified for the MaAsLin2 runs. The metadata type selected is longitudinal and the static covariate in the study metadata is "age". The reduced number of permutations reduces the runtime for the three permanova calculations. The reference is provided to MaAsLiN2 since diagnosis is a variable with more than two levels to set the reference variable of "nonIBD" for the module and the resulting box plots.

Outputs include a folder for each MaAsLin2 run plus figures folders and a report.


# WDL workflow

A mtx workflow based on the bioBakery ANADAMA2 wmgx workflows.

This workflow is currently installed in the Terra workspace: https://app.terra.bio/#workspaces/rjxmicrobiome/mtx_workflow .

The WDL is located in this repository at: `biobakery_workflows/workflows/wtx.wdl` . 

**Inputs**

The workflow has eleven required inputs and nine optional inputs. 

*Required inputs*
The workflow requires eleven inputs for each run. Five inputs can be modified for each project where as the other six inputs would only be modified with software version changes.
* ProjectName : The name of the sequencing project. The final output report and zip archive will use this name (only alphanumeric characters allowed).
* InputExtension : The extension for all of the input files (example ".fastq.gz")
* InputRead1Identifier : The identifier in the file name for those files that are read1 (example ".R1")
* InputRead2Identifier : The identifier in the file name for those files that are read2 (example ".R2")
* InputRead1Files : A file path (in google bucket) with a list of all of the read1 files. This file must have the full paths to all of the files and is only expected to include the read1 files (not those for read2). The names for each of the samples will be computed based on the read pair identifier and the input file extension provided. For example a file named SAMPLE1.R1.fastq.gz would have a sample name of "SAMPLE1", a read1 identifier of ".R1". and an extension of ".fastq.gz". It is expected that each sample with have two files (one file for each read of the pair). 

To generate a file to use as input for InputRead1Files, follow the Terra instructions https://support.terra.bio/hc/en-us/articles/360033353952-Creating-a-list-file-of-reads-for-input-to-a-workflow , adding to command #2 the InputRead1Identifier and the InputExtension. For example with InputRead1Identifier = ".R1" and InputExtension = ".fastq.gz" command #2 would now be 
`gsutil ls gs:/your_data_Google_bucket_id/ | grep ".fastq.gz" | grep ".R1" > ubams.list` . Also since for this workflow we are looking for fastq or fastq.gz input files you might change the name of the file list in this command from "ubams.list" to "fastq_list.txt" . 

These six required inputs would only be modified if the versions of Kneaddata and HUMAnN v2 change. These are databases that are specifically tied to the software version.
* versionSpecificChocophlan : The Chocophlan database used by HUMAnN. This is located at `databases/humann/full_chocophlan_plus_viral.v0.1.1.tar.gz` in this workspace google bucket.
* versionSpecifichumanDB : The human reference database used by Kneaddata. This is located at `databases/kneaddata/Homo_sapiens_hg37_human_contamination_Bowtie2_v0.1.tar.gz` in this workspace google bucket.
* versionSpecifictranscriptDB : The human rrna reference database used by Kneaddata. This is located at `databases/kneaddata/Homo_sapiens_hg38_transcriptome_Bowtie2_v0.1.tar.gz` in this workspace google bucket. 
* versionSpecificrrnaDB : The SILVA rrna reference database used by Kneaddata. This is located at `databases/kneaddata/SILVA_128_LSUParc_SSUParc_ribosomal_RNA_v0.2.tar.gz` in this workspace google bucket. 
* versionSpecificUniRef90 : The uniref90 reference database used by HUMAnN. This is located at `databases/humann/uniref90_annotated_1_1.tar.gz` in this workspace google bucket.
* versionSpecificUtilityMapping : The utility mapping database used by HUMAnN. This is located at `databases/humann/full_utility_mapping_1_1.tar.gz` in this workspace google bucket.

*Optional inputs*
There are an additional ten optional inputs for each workflow run. These are not required. If not set, the default values will be used.
* bypassFunctionalProfiling (Default = false): This set to true will bypass running functional profiling and all of the downstream tasks including normalization and merging of the functional data products including gene families, ecs, and pathways.
* dataType (Default = "mtx"): This is the sequencing data type (mtx or mgx).
* inputMetadataFile (Default = None) : This file is used with the visualization task to annotate the figures with metadata.
* MaxMemGB_FunctionalProfileTasks (Default = 32 Gb): This is the max memory to request for each HUMAnN v3.0 task. This might need to be increased for larger input files.
* MaxMemGB_QualityControlTasks (Default = 8 Gb): This is the max memory to request for each Kneaddata task. This might need to be increased for larger input files.
* MaxMemGB_TaxonomicProfileTasks (Default = 24 Gb): This is the max memory to request for each MetaPhlAn v3.0 task. This might need to be increased for larger input files.
* preemptibleAttemptsOverride (Default = 2): This setting determines how many times to rerun one of the main compute tasks (HUMAnN v3.0, Kneaddata, and MetaPhlAn v3.0) on pre-emptible instances. If set to zero a non-pre-emptible instance will be used.

There are three additional optional inputs that can be used to run with one or more custom databases.
* customQCDB1 (Default = None) : Provide a custom bowtie2 formatted datatabase to use for the quailty control step instead of the default human reference.
* customQCDB2 (Default = None) : Provide a second custom bowtie2 formatted database to be used in addition to the other custom database provided.
* customQCDB3 (Default = None) : Provide a third custom bowtie2 formatted database to be used in addition to the other custom database provided.
There are an additional nine optional inputs for each workflow run. These are not required. If not set, the default values will be used.

**Outputs**

The workflow has several intermediate outputs and a final zip archive that includes a report of exploratory figures plus compiled data tables. Each task has its own folder in the google bucket output folder with a sub-folder for each time it is run. The outputs of interest, including their respective folders, are described below. `$SAMPLE_NAME` is the name of the sample included in the original raw files. For example, SAMPLE1.R1.fastq.gz would have a sample name of "SAMPLE1".

* call-QualityControl (with sub-folders for each sample, in each subfolder there are the following files)
  * `$SAMPLE_NAME.fastq.gz` : This is the file of reads after running through QC.
  * `$SAMPLE_NAME.log` : This is the log from Kneaddata that includes read counts.
  * `glob*/$SAMPLE_NAME_DB_contam*.fastq.gz` : These are the reads that mapped to the reference database (with name `$DB`) for this sample.
  * `glob*/$SAMPLE_NAME_[R1|R2].[html|zip]` : These are the output files from running fastqc on read1 and read2 prior to running quality control.
* call-FunctionalProfile (with sub-folders for each sample, in each subfolder there are the following files)
  * `$SAMPLE_NAME.log` : This is the log from the HUMAnN v2.0 that includes read alignment counts.
  * `glob*/$SAMPLE_NAME_bowtie2_unaligned.fa` : These are the unaligned reads from running the nucleotide search.
  * `glob*/$SAMPLE_NAME_diamond_unaligned.fa` : These are the unaligned reads from running the translated search.
* call-VisualizationReport
  * `$PROJECT_NAME_visualization.zip` : This folder contains a visualization report plus final compiled data tables.
    * `wmgx_report.pdf` : This is the exploratory report of tables and figures.
    * `data/humann2_feature_counts.tsv` : This contains the feature counts (pathways, gene families, ecs) for each sample.
    * `data/humann2_read_and_species_counts.tsv` : This contains the counts of reads aligning at each step plus the total number of species identified for each sample.
    * `data/kneaddata_read_count_table.tsv` : This contains the read counts (split into pairs and orphans) for each step in the quality control process for each sample.
    * `data/metaphlan2_taxonomic_profiles.tsv` : This contains the merged taxonomic profiles for all samples.
    * `data/microbial_counts_table.tsv` : This table includes counts ratios for each step of the quality control process for all samples.
    * `data/pathabundance_relab.tsv` : This is a merged table of the pathway abundances for all samples normalized to relative abundance.
    * `data/qc_counts_orphans_table.tsv` : This is table with the total number of orphan reads not aligning to each of the reference tables.
    * `data/qc_counts_pairs_table.tsv` : This is table with the total number of paired reads not aligning to each of the reference tables.
    * `data/taxa_counts_table.tsv`: This table includes the total number of species and genera before and after filtering.
    * `data/top_average_pathways_names.tsv` : This table includes the top pathways by average abundance, with their full names, including average abundance and variance.

**Run a demo**

A demo data set is included in the Terra workspace. The demo set includes six paired samples (three MTX and three MGX) from IBDMDB plus a small metadata file. Using preemptive instances, this demo set will cost about $5 to run.

IBDMDB (6 sample) demo run configuration:
* ProjectName : `"ibdmdb_demo"` (this can be any string you would like)
* InputExtension : `".fastq.gz"`
* InputRead1Identifier : `"_R1"`
* InputRead2Identifier : `"_R2"`
* InputRead1Files : `"gs://fc-7130738a-5cde-4238-b00a-e07eba6047f2/IBDMDB/ibdmdb_file_list.txt"`
* inputMetadataFile : `"gs://fc-7130738a-5cde-4238-b00a-e07eba6047f2/IBDMDB/ibdmdb_demo_metadata.txt"`

Required software specific databases:
* versionSpecificChocophlan : `"gs://fc-7130738a-5cde-4238-b00a-e07eba6047f2/databases/humann/full_chocophlan_plus_viral.v0.1.1.tar.gz"`
* versionSpecifichumanDB : `"gs://fc-7130738a-5cde-4238-b00a-e07eba6047f2/databases/kneaddata/Homo_sapiens_hg37_human_contamination_Bowtie2_v0.1.tar.gz"`
* versionSpecifictranscriptDB: `"gs://fc-7130738a-5cde-4238-b00a-e07eba6047f2/databases/kneaddata/SILVA_128_LSUParc_SSUParc_ribosomal_RNA_v0.2.tar.gz"`
* versionSpecificrrnaDB : `"gs://fc-7130738a-5cde-4238-b00a-e07eba6047f2/databases/kneaddata/Homo_sapiens_hg38_transcriptome_Bowtie2_v0.1.tar.gz"` 
* versionSpecificUniRef90 : `"gs://fc-7130738a-5cde-4238-b00a-e07eba6047f2/databases/humann/uniref90_annotated_1_1.tar.gz"`
* versionSpecificUtilityMapping : `"gs://fc-7130738a-5cde-4238-b00a-e07eba6047f2/databases/humann/full_utility_mapping_1_1.tar.gz"``

Optional custom databases (to run with one or more custom databases instead of the default references used in QC)
* customQCDB1 : `"gs://fc-7130738a-5cde-4238-b00a-e07eba6047f2/databases/kneaddata/Clupus_bowtie2.tar.gz"`
* customQCDB2 : `"gs://fc-7130738a-5cde-4238-b00a-e07eba6047f2/databases/kneaddata/ClupusRNA_bowtie2.tar.gz"`

Refer to the section above for descriptions of the output files generated by running the workflow.

Example output files from running the IBDMDB data set with metadata can be found in this workspace in the folder `IBDMDB/final_outputs/ibdmdb_demo_visualizations.zip`.

## Contributions ##
Thanks go to these wonderful people:
