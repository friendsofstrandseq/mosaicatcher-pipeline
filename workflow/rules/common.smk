import collections
import pandas as pd
import yaml

# from scripts.utils import handle_input, make_log_useful, pipeline_aesthetic_start
from scripts.utils import make_log_useful, pipeline_aesthetic_start, email_html
import os, sys, subprocess, datetime

# Solve LC_CTYPE issue

os.environ["LC_CTYPE"] = "C"

# Snakemake imports numpy, whose OpenBLAS starts one idle thread per host core
# when the controller starts: ~135 threads per controller on a 128-core login
# node, where a user may hold 1000 tasks in total. A handful of parallel runs then
# makes login1 refuse to fork ("fork: Resource temporarily unavailable"). The
# threads exist before this file is read, so only the environment can prevent them.
if (
    "SLURM_JOB_ID" not in os.environ
    and "OPENBLAS_NUM_THREADS" not in os.environ
    and (os.cpu_count() or 1) > 32
):
    from snakemake.logging import logger

    logger.warning(
        f"OpenBLAS started ~{os.cpu_count()} idle threads in this Snakemake "
        "process (one per core). Start Snakemake with "
        "`export OPENBLAS_NUM_THREADS=1` to spare the login node's per-user "
        "task limit (fork failures)."
    )


# Helper Functions


def get_species_from_reference(reference):
    """
    Derive species name from reference genome identifier.
    Returns species name for BSgenome package construction.

    Examples:
        mm10, mm39 -> Mmusculus
        hg19, hg38 -> Hsapiens
        T2T -> Hsapiens (human T2T assembly)
    """
    ref_lower = reference.lower()
    if ref_lower.startswith("mm"):
        return "Mmusculus"
    elif ref_lower.startswith("hg") or ref_lower == "t2t":
        return "Hsapiens"
    else:
        return None


# CONDA ENVS

conda_envs = ["mc_base", "rtools", "mc_bioinfo_tools"]
conda_envs += (
    ["scNOVA_DL", "scNOVA_bioinfo_tools", "scNOVA_R"]
    if config["scNOVA"] is True
    else []
)

if config["paired_end"] is True:
    pair = ["1", "2"]
else:
    pair = ["1"]

# print(config["data_location"])

if config["ashleys_pipeline"] is True and config["genecore"] is True:
    config["data_location"] = config["abs_path"].join(
        config["data_location"].split("/")[:-1]
    )


envvars:
    "LC_CTYPE",


if config["list_commands"] is True:
    pipeline_aesthetic_start.argparse_help(config)


# Start with aesthetic pipeline config presentation
onstart:
    # (`container` must not start a line: Snakemake's parser reads it as the container directive)
    pipeline_aesthetic_start.pipeline_aesthetic_start(
        config, samples=dict_cells_nb_per_sample, container=docker_container
    )
    write_version_stamps()
    provenance_onstart()
    # subprocess.Popen(
    #     "rsync --ignore-existing -avzh config/config.yaml {folder_path}/config".format(
    #         folder_path=config["data_location"]
    #     ),
    #     shell=True,
    #     stdout=subprocess.PIPE,
    # )



exclude = [
    "._.DS_Store",
    ".DS_Store",
    "all",
    "ashleys_counts",
    "bam",
    "cell_selection",
    "config",
    "counts",
    "fastq",
    "fastqc",
    "haplotag",
    "log",
    "merged_bam",
    "mosaiclassifier",
    "normalizations",
    "ploidy",
    "plots",
    "predictions",
    "segmentation",
    "snv_calls",
    "stats",
    "strandphaser",
    "fs",
]


# ========================================
# Genome Registry Helper Functions
# ========================================


def get_genome_metadata(key=None):
    """
    Get metadata for the current reference genome.

    Args:
        key: Specific metadata field to retrieve (optional)
    Returns:
        Full metadata dict if key=None, else specific value
    """
    ref = config["reference"]
    if ref not in config["references_data"]:
        raise ValueError(
            f"Reference genome '{ref}' not found in references_data configuration"
        )

    metadata = config["references_data"][ref]

    if key is None:
        return metadata
    elif key in metadata:
        return metadata[key]
    else:
        raise KeyError(f"Metadata key '{key}' not found for reference '{ref}'")


def get_species():
    """Get species name for current genome (e.g., 'Hsapiens', 'Mmusculus')"""
    return get_genome_metadata("species")


def get_reference_fasta(reference=None):
    """
    Get reference FASTA path, respecting reference_base_dir configuration.

    If reference_base_dir is set (e.g., in HPC profile), constructs path using that directory.
    Otherwise, falls back to the configured reference_fasta path.

    Args:
        reference: Reference genome name (e.g., 'hg38'). If None, uses config["reference"]
    Returns:
        Path to reference FASTA file
    """
    if reference is None:
        reference = config["reference"]

    # Get reference_base_dir if configured (e.g., for multi-user HPC setups)
    ref_base_dir = config.get("reference_base_dir")

    if ref_base_dir:
        # Use reference_base_dir to construct path
        final = f"{ref_base_dir}/{reference}.fa"
    else:
        # Fall back to configured reference_fasta path
        final = config["references_data"][reference]["reference_fasta"]

    return final


def reference_missing(*paths):
    """True if any of the given reference files does not exist yet.

    Download/index rules for shared references are only defined when this is
    True. An existing reference then has no producing rule and is a plain
    source file for Snakemake, so a changed conda env, code or params can never
    schedule a re-download or re-index that would overwrite a shared file.
    """
    return not all(os.path.exists(p) for p in paths)


# ========================================
# Reference directory resolution
# ========================================
# The EMBL profiles set reference_base_dir in their `config:` block, but any
# `--config key=value` on the command line replaces that whole block (and a
# profile `configfile:` is replaced by any `--configfile`). reference_base_dir
# then fell back to workflow/data/ref_genomes and the genome was downloaded and
# bwa-indexed again (1-2 h) next to the pipeline. The directory is therefore
# resolved here, from the config files, independently of the command line.

REPO_REFERENCE_DIR = "workflow/data/ref_genomes"


def needed_reference_files(base_dir, reference):
    """FASTA, .fai and, when reads are aligned, the bwa index."""
    fasta = f"{base_dir}/{reference}.fa"
    exts = [".fai"]
    if config.get("ashleys_pipeline") is True:
        exts += [".amb", ".ann", ".bwt", ".pac", ".sa"]
    return [fasta] + [fasta + ext for ext in exts]


def reference_complete(base_dir, reference):
    return all(os.path.exists(p) for p in needed_reference_files(base_dir, reference))


def find_shared_reference_dir(reference):
    """First directory of shared_reference_dirs with a complete copy, or None."""
    for d in config.get("shared_reference_dirs") or []:
        if d and reference_complete(os.path.normpath(d), reference):
            return os.path.normpath(d)
    return None


def resolve_reference_base_dir():
    """Return (directory or None, how it was chosen).

    1. reference_base_dir from the config (config file, --config or profile).
    2. A shared copy (shared_reference_dirs), only when the selected reference
       still uses the in-repo default path and that copy is not complete.
    3. None: references_data.<reference>.reference_fasta is used as is.
    """
    reference = config["reference"]
    explicit = config.get("reference_base_dir")
    if explicit:
        return os.path.normpath(explicit), "config"
    fasta = config["references_data"][reference].get("reference_fasta", "")
    if os.path.dirname(fasta) == REPO_REFERENCE_DIR and not reference_complete(
        REPO_REFERENCE_DIR, reference
    ):
        shared = find_shared_reference_dir(reference)
        if shared:
            return shared, "shared copy found in shared_reference_dirs"
    return None, "references_data.{}.reference_fasta".format(reference)


_ref_dir, _ref_dir_source = resolve_reference_base_dir()
if _ref_dir:
    config["reference_base_dir"] = _ref_dir

# Refuse to download or re-index a reference when a complete shared copy exists:
# that is a 1-2 h detour, and the target is often a directory other users cannot
# write to. Set allow_reference_build=True to build it anyway.
if _ref_dir and not reference_complete(_ref_dir, config["reference"]):
    _shared = find_shared_reference_dir(config["reference"])
    if (
        _shared
        and os.path.realpath(_shared) != os.path.realpath(_ref_dir)
        and not config.get("allow_reference_build", False)
    ):
        _missing = [
            os.path.basename(p)
            for p in needed_reference_files(_ref_dir, config["reference"])
            if not os.path.exists(p)
        ]
        raise ValueError(
            f"Reference '{config['reference']}' is incomplete in "
            f"reference_base_dir={_ref_dir} (missing: {', '.join(_missing)}), so it "
            f"would be downloaded and/or bwa-indexed there (up to 1-2 h), while a "
            f"complete copy exists in {_shared}.\n"
            f"Use it with: --config reference_base_dir={_shared}\n"
            f"or remove reference_base_dir from your config/command line (the shared "
            f"copy is then found automatically).\n"
            f"To build the reference in {_ref_dir} anyway: --config allow_reference_build=True"
        )

if workflow.is_main_process:
    logger.info(
        "Reference genome: {} (from {})".format(get_reference_fasta(), _ref_dir_source)
    )


def get_species_id():
    """Get NCBI Taxonomy ID for current genome (e.g., 9606 for human, 10090 for mouse)"""
    return get_genome_metadata("species_id")


def get_common_name():
    """Get common species name (e.g., 'human', 'mouse', 'dog')"""
    return get_genome_metadata("common_name")


def get_chromosomes():
    """
    Get chromosome list for current genome.
    Respects user-defined chromosomes or uses default from metadata.
    """
    # If user specified custom chromosomes, use those
    user_chroms = config.get("chromosomes", None)
    default_chroms = get_genome_metadata("chromosomes")

    # Check if user_chroms matches default (unmodified)
    if user_chroms and user_chroms != default_chroms:
        return user_chroms
    else:
        return default_chroms


def get_bin_bed_file():
    """Get bin BED file path for current genome.

    bin_bed_file is either the path of a static BED, or "auto": the BED is then
    generated from the reference .fai with the configured window (rule
    generate_bin_bed), on the grid of `mosaicatcher count`. "auto" works for any
    genome with a .fai, and for any window size.
    """
    bed = get_genome_metadata("bin_bed_file")
    if bed == "auto":
        return get_auto_bin_bed_file()
    return bed


def get_auto_bin_bed_file():
    """Path of the bin BED generated by rule generate_bin_bed for this run."""
    return "{}/config/bins/{}.bin_{}.bed".format(
        config["data_location"], config["reference"], config["window"]
    )


def get_gc_matrix_file():
    """Get GC matrix file path for current genome"""
    return get_genome_metadata("gc_matrix_file")


def supports_module(module_name):
    """
    Check if current genome supports a specific module.

    Args:
        module_name: One of 'scnova', 'hgsvc_normalization', 'arbigent', 'multistep_normalization'
    Returns:
        bool: True if module is supported
    """
    key = f"supports_{module_name}"
    return get_genome_metadata(key)


def get_chromosome_display_string():
    """Get formatted chromosome string for display (e.g., 'chr1..22,chrX,chrY')"""
    pattern = get_genome_metadata("chromosome_pattern")
    return pattern


def validate_genome_metadata():
    """
    Validate that current genome has all required metadata fields.
    Called during pipeline startup.
    """
    required_fields = [
        "reference_fasta",
        "R_reference",
        "species",
        "species_id",
        "common_name",
        "chromosome_count",
        "chromosomes",
        "bin_bed_file",
        "gc_matrix_file",
        "supports_scnova",
        "supports_hgsvc_normalization",
        "supports_arbigent",
        "supports_multistep_normalization",
    ]

    ref = config["reference"]
    metadata = config["references_data"][ref]

    missing = [f for f in required_fields if f not in metadata]
    if missing:
        raise ValueError(
            f"Genome '{ref}' is missing required metadata fields: {', '.join(missing)}\n"
            f"Please update references_data in config.yaml"
        )

    # Validate chromosome list matches count
    chrom_count = len(metadata["chromosomes"])
    expected = metadata["chromosome_count"]
    if chrom_count != expected:
        raise ValueError(
            f"Genome '{ref}' chromosome count mismatch: "
            f"found {chrom_count} chromosomes but metadata specifies {expected}"
        )


# ========================================
# Genome Registry Initialization
# ========================================

# Validate genome metadata on startup
validate_genome_metadata()

# Set chromosomes from genome metadata if not already set by user
if "chromosomes" not in config or not config["chromosomes"]:
    config["chromosomes"] = get_chromosomes()


if config["chromosomes_to_exclude"]:
    chroms_init = config["chromosomes"]
    chroms = [e for e in chroms_init if e not in config["chromosomes_to_exclude"]]
    config["chromosomes"] = chroms

# # List of assertions to verify
# if config["genecore"] is False:
#     l_samples = os.listdir(config["data_location"])
# #     assert (
# #         "fastq" not in l_samples
# #     ), "fastq folder found in the {} data_location specified: please specify a parent folder".format(
# #         config["data_location"]
# #     )

if config["ashleys_pipeline"] is True:
    assert (
        config["ashleys_pipeline"] != config["input_bam_legacy"]
    ), "ashleys_pipeline and input_bam_legacy parameters cannot both be set to True"


if (
    config["hgsvc_based_normalized_counts"] is True
    and config["multistep_normalisation_for_SV_calling"] is True
):
    assert (
        config["hgsvc_based_normalized_counts"]
        != config["multistep_normalisation_for_SV_calling"]
    ), "hgsvc_based_normalized_counts and multistep_normalisation_for_SV_calling parameters cannot both be set to True, parameters are mutually exclusive"


if config["multistep_normalisation_for_SV_calling"] is True:
    assert (
        config["multistep_normalisation_for_SV_calling"]
        == config["multistep_normalisation"]
    ), "multistep_normalisation parameter should be set to True"

# if (config["multistep_normalisation_for_SV_calling"] is True):
#     assert config["multistep_normalisation_for_SV_calling"] == config["ashleys_pipeline"], "ashleys_pipeline parameter should be set to True when multistep_normalisation_for_SV_calling is used"

if config["ashleys_pipeline_only"] is True:
    assert (
        config["ashleys_pipeline_only"] == config["ashleys_pipeline"]
    ), "ashleys_pipeline parameter should be set to True when ashleys_pipeline_only is also set to True"

if config["breakpointR_only"] is True:
    assert (
        config["breakpointR_only"] == config["breakpointR"]
    ), "breakpointR parameter should be set to True when breakpointR_only is also set to True"
    assert (
        config["breakpointR_only"] != config["whatshap_only"]
    ), "breakpointR_only and whatshap_only parameters cannot both be set to True, parameters are mutually exclusive"

if config["whatshap_only"] is True:
    assert (
        config["whatshap_only"] != config["breakpointR_only"]
    ), "whatshap_only and breakpointR_only parameters cannot both be set to True, parameters are mutually exclusive"

if config["scNOVA"] is True:
    if not supports_module("scnova"):
        supported_genomes = [
            k for k, v in config["references_data"].items() if v.get("supports_scnova")
        ]
        raise ValueError(
            f"scNOVA module is not supported for reference genome '{config['reference']}'. "
            f"scNOVA requires human-specific gene annotations. "
            f"Supported genomes: {supported_genomes}"
        )
    # print(config["chromosomes_to_exclude"])
    assert (
        "chrY" in config["chromosomes_to_exclude"]
    ), "chrY is not handled by scNOVA yet, please remove it from config['chromosomes'] and add it to config['chromosomes_to_exclude']"

# HGSVC normalization check
if config["hgsvc_based_normalized_counts"] is True:
    if not supports_module("hgsvc_normalization"):
        raise ValueError(
            f"HGSVC-based normalization is not supported for reference genome '{config['reference']}'. "
            f"HGSVC normalization requires population-level human Strand-seq data (currently hg38 only). "
            f"Consider using multistep_normalisation instead."
        )


# Ploidy configuration validation
if config.get("ploidy", True) is False:
    logger.warning(
        "⚠️  [WARNING] Ploidy estimation is disabled — using default diploid assumption for bcftools regenotyping."
    )


# Removed options: a user config that still sets them keeps working, the keys
# are dropped with a deprecation warning.
DEPRECATED_CONFIG_KEYS = {
    "split_qc_plot": "the per-cell split of the QC counts PDF (rule divide_pdf) was removed",
    "plottype_consistency": "the SV consistency barplots were removed",
    "plottype_clustering": "the SV clustering plots (sv_clustering/) were removed",
}
for deprecated_key, reason in DEPRECATED_CONFIG_KEYS.items():
    if deprecated_key in config:
        config.pop(deprecated_key)
        logger.warning(
            f"⚠️  [DEPRECATED] Config key '{deprecated_key}' is ignored: {reason}. "
            "Remove it from your configuration."
        )


if config["strandscape_labels_path"]:
    folder_location = config["abs_path"].join(
        config["strandscape_labels_path"].split("/")[:-1]
    )
    labels_path = f"{folder_location}/labels.tsv"
    assert os.path.isfile(labels_path)
    ashleys_labels = pd.read_csv(labels_path, sep="\t")
    strandscape_labels = pd.read_csv(config["strandscape_labels_path"], sep="\t")
    # print(ashleys_labels)
    # print(strandscape_labels)
    assert ashleys_labels.shape[0] == strandscape_labels.shape[0]
    assert (
        ashleys_labels.cell.values.tolist() == strandscape_labels.cell.values.tolist()
    )


# Configure if handle_input needs to be based on bam or fastq
bam = True if config["ashleys_pipeline"] is False else False


# Simple class to retrieve automatically files in the fastq/bam folder and create a config dataframe
class HandleInput:
    def __init__(
        self,
        input_path,
        output_path,
        check_sm_tag=False,
        bam=True,
        genecore=False,
        genecore_path=str,
    ):
        # print(input_path)
        # print(genecore_path)
        # print("\n")
        if genecore is False:
            df_config_files = self.handle_input_data(thisdir=input_path, bam=bam)
        elif genecore is True:
            df_config_files, d_master = self.handle_input_data_genecore(
                thisdir=genecore_path
            )
            self.d_master = d_master

        os.makedirs(os.path.dirname(output_path), exist_ok=True)
        df_config_files.to_csv(output_path, sep="\t", index=False)
        self.df_config_files = df_config_files

    @staticmethod
    def handle_input_data_genecore(thisdir):
        """_summary_

        Args:
            thisdir (_type_): _description_
            exclude_list (_type_, optional): _description_. Defaults to list.

        Returns:
            _type_: _description_
        """
        from pprint import pprint
        from collections import Counter

        directory_path = f"{config['genecore_prefix']}/{config['genecore_date_folder']}"

        l = sorted([e for e in os.listdir(directory_path) if e.endswith(".txt.gz")])

        complete_df_list = list()
        # print(thisdir)
        genecore_prefix = config["genecore_prefix"]
        date_folder = config["genecore_date_folder"]
        # print(f"{genecore_prefix}/{date_folder}")

        # Pattern to extract sample name and index
        pattern = re.compile(r"(.*_lane1)(.*?)(iTRU|PE20)(.*?)(\d{2})(?:_1_|_2_)")

        samples = list()
        prefixes = list()
        indexes = list()
        plate_types = list()
        d_master = collections.defaultdict(
            lambda: {
                "indexes": set(),
                "file_prefix": "",
                "plate_type": "",
                "index_pattern": "",
                "cell_ids": set(),
            }
        )

        # First pass: Count occurrences of each sample_name
        file_counts_per_sample = Counter()
        for file_path in l:
            match = pattern.search(file_path)
            if match:
                sample_name = match.group(2)
                file_counts_per_sample[sample_name] += 1

        # from pprint import pprint

        # pprint(file_counts_per_sample)

        # Second pass: Process files and determine plate type per sample
        for j, file_path in enumerate(sorted(l)):
            match = pattern.search(file_path)
            if match:
                # for index_j, group in enumerate(match.groups()):
                #     print(group, index_j)
                sample_name = match.group(2)
                index = match.group(4)
                cell_id = match.group(5)
                indexes.append(index)
                d_master[sample_name]["indexes"].add(index)
                d_master[sample_name]["cell_ids"].add(cell_id)
                file_count = file_counts_per_sample[sample_name]

                # Determine plate type using modulo 96 operation
                if file_count % config["default_modulo"] != 0:
                    raise ValueError(
                        f"Invalid file count for sample {sample_name} with file count {file_count}. Must be a multiple of {config['default_modulo']}."
                    )
                plate_type = int(file_count / 2)

                if (j + 1) % file_count == 0:
                    prefixes.append(match.group(3))
                    d_master[sample_name]["file_prefix"] = match.group(1)
                    d_master[sample_name]["index_pattern"] = match.group(3)
                    plate = directory_path.split("/")[-1]
                    samples.append(sample_name)
                    plate_types.append(plate_type)
                    d_master[sample_name]["plate_type"] = plate_type
        # pprint(d_master)

        samples_to_process = (
            config["samples_to_process"]
            if len(config["samples_to_process"]) > 0
            else list(d_master.keys())
        )

        config["data_location"] = "{data_location}/{genecore_date_folder}".format(
            data_location=config["data_location"],
            genecore_date_folder=config["genecore_date_folder"],
        )

        genecore_list = [
            expand(
                "{data_location}/{sample}/fastq/{sample}{regex_element}{index}{cell_nb}.{pair}.fastq.gz",
                data_location=config["data_location"],
                sample=sample,
                regex_element=d_master[sample]["index_pattern"],
                index=d_master[sample]["indexes"],
                cell_nb=d_master[sample]["cell_ids"],
                # cell_nb=[str(e).zfill(2) for e in list(range(1, 97))],
                pair=pair,
            )
            for sample in d_master
            if sample in samples_to_process
        ]
        genecore_list = [sub_e for e in genecore_list for sub_e in e]
        # pprint(genecore_list)
        # pprint(d_master)

        complete_df_list = list()

        for sample in d_master:
            df = pd.DataFrame(
                [
                    {"File": os.path.basename(f), "Folder": os.path.dirname(f)}
                    for f in genecore_list
                    if sample in f
                ]
            )
            if df.shape[0] > 0:
                df["File"] = df["File"].str.replace(".fastq.gz", "", regex=True)
                df["Sample"] = sample
                df["Pair"] = df["File"].apply(lambda r: r.split(".")[1])
                df["Cell"] = df["File"].apply(lambda r: r.split(".")[0])
                df["Full_path"] = df[["Folder", "File"]].apply(
                    lambda r: f"{r['Folder']}/{r['File']}.fastq.gz", axis=1
                )

                df["Genecore_path"] = df["File"].apply(
                    lambda r: f"{config['genecore_prefix']}/{config['genecore_date_folder']}/{d_master[sample]['file_prefix']}{r.replace('.', '_')}_sequence.txt.gz"
                )
                df["Genecore_file"] = df["File"].apply(
                    lambda r: f"{d_master[sample]['file_prefix']}{r.replace('.', '_')}"
                )
                df["Genecore_file"] = df["Genecore_file"].apply(
                    lambda r: "_".join(r.split("_")[:-1])
                )

                # Concat dataframes for each sample & output
                complete_df_list.append(df)

        complete_df = pd.concat(complete_df_list)

        complete_df = complete_df.sort_values(by=["Cell", "File"]).reset_index(
            drop=True
        )
        pd.options.display.max_colwidth = 200
        # print(complete_df)
        return complete_df, d_master

    @staticmethod
    def handle_input_data(thisdir, exclude_list=list, bam=bool):
        """_summary_
        Args:
            thisdir (_type_): _description_
            exclude_list (_type_, optional): _description_. Defaults to list.
        Returns:
            _type_: _description_
        """
        # Extension & folder based on bam boolean input
        ext = ".bam" if bam is True else ".fastq.gz"
        folder = "bam" if bam is True else "fastq"
        complete_df_list = list()
        # List of folders/files to not consider (restrict to samples only)

        l_to_process = [
            e
            for e in os.listdir(thisdir)
            if e not in exclude and e.endswith(".zip") is False
        ]
        if config["samples_to_process"]:
            l_to_process = [
                e for e in l_to_process if e in config["samples_to_process"]
            ]

        for sample in l_to_process:
            # Create a list of  files to process for each sample
            l_files_all = [
                f
                for f in os.listdir(
                    "{thisdir}/{sample}/{folder}/".format(
                        thisdir=thisdir, sample=sample, folder=folder
                    )
                )
                if f.endswith(ext)
            ]

            # print(l_files_all)

            for f in l_files_all:
                if len(f.split("_")) == 4:
                    assert (
                        len(f.split("_")) != 4
                    ), "Your file name is using 4 times the '_' character, which is currently not supported by ashleys-qc, please rename your files"

            # Dataframe creation
            df = pd.DataFrame([{"File": f} for f in l_files_all])
            df["File"] = df["File"].str.replace(ext, "", regex=True)
            df["Folder"] = thisdir
            df["Sample"] = sample
            df["Cell"] = df["File"].apply(lambda r: r.split(".")[0])
            df["Full_path"] = "{thisdir}/{sample}/{folder}/".format(
                thisdir=thisdir, sample=sample, folder=folder
            )
            df["Full_path"] = df["Full_path"] + df["File"] + ext
            # print(df)

            complete_df_list.append(df)

        # Concat dataframes for each sample & output
        complete_df = pd.concat(complete_df_list)
        complete_df = complete_df.sort_values(by=["Cell", "File"]).reset_index(
            drop=True
        )
        # print(complete_df)
        return complete_df


# GENECORE


def findstem(arr):
    # Determine size of the array
    n = len(arr)

    # Take first word from array
    # as reference
    s = arr[0]
    l = len(s)

    res = ""

    for i in range(l):
        for j in range(i + 1, l + 1):
            # generating all possible substrings
            # of our reference string arr[0] i.e s
            stem = s[i:j]
            k = 1
            for k in range(1, n):
                # Check if the generated stem is
                # common to all words
                if stem not in arr[k]:
                    break

            # If current substring is present in
            # all strings and its length is greater
            # than current result
            if k + 1 == n and len(res) < len(stem):
                res = stem

    return res


# Create configuration file with samples

# print("config['data_location']")
# print(config["data_location"])

c = HandleInput(
    input_path=config["data_location"],
    genecore_path="{genecore_prefix}".format(
        genecore_prefix=config["genecore_prefix"],
    ),
    # genecore_path="{genecore_prefix}/{genecore_date_folder}".format(
    #     genecore_prefix=config["genecore_prefix"],
    #     genecore_date_folder=config["genecore_date_folder"],
    # ),
    output_path="{data_location}/config/config_df.tsv".format(
        data_location=config["data_location"]
    ),
    check_sm_tag=False,
    bam=bam,
    genecore=config["genecore"],
)
# df_config_files = c.df_config_files
if config["genecore"] is True:
    d_master = c.d_master

# Read config file previously produced
df_config_files = c.df_config_files
df_config_files["Selected"] = True

# List of available samples
samples = list(sorted(list(df_config_files.Sample.unique().tolist())))


# scNOVA dedicated - to handle only selected cells labeled by the user /& ashleys
if config["scNOVA"] is True:
    l = list()
    # print(samples)
    for sample in samples:
        # Path of the labels file
        labels_path = "{folder}/{sample}/cell_selection/labels.tsv".format(
            folder=config["data_location"], sample=sample
        )

        assert os.path.isfile(
            labels_path
        ), "Ashleys labels were not computed yet, use first ashleys mode to perform cell selection"

        # print(labels_path)
        if os.path.exists(labels_path):
            # Read df
            tmp_df_labels_selected = pd.read_csv(labels_path, sep="\t")[
                ["cell", "prediction"]
            ]
            # Reformat to match #df_config_files
            tmp_df_labels_selected = tmp_df_labels_selected.rename(
                {"cell": "Cell", "prediction": "Selected"}, axis=1
            )
            tmp_df_labels_selected["Cell"] = tmp_df_labels_selected["Cell"].str.replace(
                ".sort.mdup.bam", "", regex=False
            )
            tmp_df_labels_selected["Selected"] = tmp_df_labels_selected[
                "Selected"
            ].astype(bool)
            # print(tmp_df_labels_selected)
            # print(df_config_files)
            # Merge dfs
            tmp_merge_df = pd.merge(
                tmp_df_labels_selected,
                df_config_files.drop(["Selected"], axis=1),
                on=["Cell"],
            )
            # Handle use-case if df don't have the same shapes
            if (
                tmp_merge_df.shape[0]
                < df_config_files.loc[df_config_files["Sample"] == sample].shape[0]
            ):
                logger.warning(
                    "⚠️  [WARNING] Shape mismatch when merging labels TSV & config TSV — falling back to config cells only."
                )
                tmp_merge_df = df_config_files.loc[
                    df_config_files["Sample"] == sample, ["Cell"]
                ]
                tmp_merge_df["Selected"] = True
            l.append(tmp_merge_df)
    # print(l)
    # Concat df to create a new one
    df_config_files_with_labels = pd.concat(l).reset_index(drop=True)
    df_config_files_with_labels.to_csv(
        "{data_location}/config/config_df_scNOVA.tsv".format(
            data_location=config["data_location"]
        )
    )

    bam_per_sample_selected = (
        df_config_files_with_labels.loc[df_config_files_with_labels["Selected"] == True]
        .groupby("Sample")["Cell"]
        .unique()
        .apply(list)
        .to_dict()
    )


# Creation of dicts to be used in the rules
dict_cells_nb_per_sample = (
    df_config_files.loc[df_config_files["Selected"] == True]
    .groupby("Sample")["Cell"]
    .nunique()
    .to_dict()
)

allbams_per_sample = df_config_files.groupby("Sample")["Cell"].apply(list).to_dict()
cell_per_sample = (
    df_config_files.loc[df_config_files["Selected"] == True]
    .groupby("Sample")["Cell"]
    .unique()
    .apply(list)
    .to_dict()
)
bam_per_sample_local = (
    df_config_files.loc[df_config_files["Selected"] == True]
    .groupby("Sample")["Cell"]
    .unique()
    .apply(list)
    .to_dict()
)

bam_per_sample = (
    df_config_files.loc[df_config_files["Selected"] == True]
    .groupby("Sample")["Cell"]
    .unique()
    .apply(list)
    .to_dict()
)


plottype_counts = (
    config["plottype_counts"]
    if config["multistep_normalisation"] is True
    else config["plottype_counts"][0]
)

if config["scNOVA"] is True:
    clones = collections.defaultdict(list)
    for sample in samples:
        subclonality_file = pd.read_csv(
            "{}/{}/scNOVA_input_user/input_subclonality.txt".format(
                config["data_location"], sample
            ),
            sep="\t",
        )
        clones[sample] = list(sorted(subclonality_file.Subclonality.unique().tolist()))
# print(clones)


def get_mem_mb(wildcards, attempt):
    mem_avail = [2, 4, 8, 16, 64]
    return mem_avail[attempt - 1] * 1000


def get_mem_mb_heavy(wildcards, attempt):
    mem_avail = [8, 16, 64, 128, 256]
    return mem_avail[attempt - 1] * 1000


def get_config_run_summary_inputs(wildcards):
    """
    Get inputs for config_run_summary rule.
    Makes ploidy_summary input conditional based on ploidy config flag.
    """
    inputs = {
        "labels": f"{wildcards.folder}/{wildcards.sample}/config/labels.tsv",
        "info_raw": f"{wildcards.folder}/{wildcards.sample}/counts/{wildcards.sample}.info_raw",
        "single_paired_end_detect": f"{wildcards.folder}/{wildcards.sample}/config/single_paired_end_detection.txt",
    }

    if config.get("ploidy", True) is True:
        inputs["ploidy_summary"] = (
            f"{wildcards.folder}/{wildcards.sample}/ploidy/ploidy_summary.txt"
        )

    return inputs


def get_call_SNVs_bcftools_inputs(wildcards):
    """
    Get inputs for call_SNVs_bcftools_chrom rule.
    Makes ploidy input conditional based on ploidy config flag.
    """
    ref_fasta = get_reference_fasta()
    inputs = {
        "bam": f"{wildcards.folder}/{wildcards.sample}/merged_bam/merged.bam",
        "bai": f"{wildcards.folder}/{wildcards.sample}/merged_bam/merged.bam.bai",
        "fasta": ref_fasta,
        "fasta_index": f"{ref_fasta}.fai",
    }

    if config.get("ploidy", True) is True:
        inputs["ploidy"] = (
            f"{wildcards.folder}/{wildcards.sample}/ploidy/ploidy_bcftools.txt"
        )

    return inputs


def notify_by_mail(status, log, note=None):
    """Build the notification (subject + plain-text body) and send it with `mail`."""
    import shlex

    with open(configfile_location, "r") as f:
        defaults = yaml.safe_load(f)
    samples_info = make_log_useful.cell_counts(
        config["data_location"], samples, dict_cells_nb_per_sample, allbams_per_sample
    )
    log_path_new = make_log_useful.make_log_useful(
        log,
        status,
        config,
        samples_info=samples_info,
        defaults=defaults,
        note=note,
        **{"container": docker_container},
    )
    subject = make_log_useful.build_subject(
        status,
        config["version"],
        config["data_location"],
        len(samples),
        config["reference"],
    )
    log_file = log[0] if isinstance(log, list) else log
    try:
        with open(log_file, "r", errors="replace") as f:
            log_text = f.read()
    except OSError:
        log_text = ""
    with open(log_path_new, "r") as f:
        text_body = f.read()

    # failure -> `email` only; success -> also `email_team` and the plate owner (see email_html.py)
    to, cc = email_html.resolve_recipients(status, config, list(samples))
    if not to:
        return
    run_part = None
    if config.get("email_run_part"):
        run_part = tuple(int(x) for x in str(config["email_run_part"]).split("/"))
    html_body = email_html.build_html(
        status,
        config,
        samples_info,
        log_text=log_text,
        **{"container": docker_container},
        start=make_log_useful.parse_start_time(log_file),
        end=datetime.datetime.now(),
        run_part=run_part,
        snakemake_log=str(log_file),
        note=note,
    )
    try:
        email_html.send_email(subject, to[0], to, cc, text_body, html_body)
    except Exception as exc:
        print(
            "HTML e-mail failed ({}), falling back to `mail` (plain text, {})".format(
                exc, ", ".join(to)
            )
        )
        # not shell(): Snakemake would interpret braces of the subject as wildcards
        subprocess.run(
            "mail -s {} {} < {}".format(
                shlex.quote(subject),
                shlex.quote(" ".join(to)),
                shlex.quote(log_path_new),
            ),
            shell=True,
            check=True,
        )


def missing_final_outputs():
    """Snakemake can end successfully although restarted jobs were never
    resubmitted (issue #172): the targets to look at before announcing or
    recording success."""
    if config.get("ashleys_pipeline") and config.get("ashleys_pipeline_only"):
        return []
    return make_log_useful.missing_outputs(get_final_output())


def onsuccess_fct(log):
    missing = missing_final_outputs()
    if missing:
        notify_by_mail(
            "ERROR",
            log,
            note=make_log_useful.incomplete_note(missing, config["data_location"]),
        )
    else:
        notify_by_mail("SUCCESS", log)


def onerror_fct(log):
    notify_by_mail("ERROR", log)


def get_scnova_final_output(wildcards):
    # WARNING

    # subclonality_file = pd.read_csv(config["scnova_subclonality"], sep="\t")
    # clones = ["clone1", "clone2"]
    # clones = config["subclonality_list"]

    # SAMPLE_NAME = "TALL03-DEA5"
    # cell_per_sample[wildcards.sample], = glob_wildcards("input_bam/{cell}.bam")
    # abbreviate_names = False

    l = [
        expand(
            "{folder}/{sample}/scNOVA_result_plots/Result_scNOVA_plots_{sample}_alternative_PLSDA.pdf",
            folder=config["data_location"],
            sample=wildcards.sample,
        ),
        expand(
            "{folder}/{sample}/scNOVA_result/{sample}_CREs_2kb_sort_num_sort_for_chromVAR.txt",
            folder=config["data_location"],
            sample=wildcards.sample,
        ),
        expand(
            "{folder}/{sample}/scNOVA_result_haplo/Deeptool_DHS_2kb_H1H2_sort.txt",
            folder=config["data_location"],
            sample=wildcards.sample,
        ),
        expand(
            "{folder}/{sample}/scNOVA_result_haplo/Deeptool_Genebody_H1H2_sort.txt",
            folder=config["data_location"],
            sample=wildcards.sample,
        ),
    ]
    l = [sub_e for e in l for sub_e in e]
    return l


def return_config_output(final_list):
    # Config section

    final_list.extend(
        expand(
            "{folder}/{sample}/config/config.yaml",
            folder=config["data_location"],
            sample=samples,
        ),
    )

    # print("CONDA ENVS")
    # print(conda_envs)

    final_list.extend(
        expand(
            "{folder}/{sample}/config/conda_export/{conda_env}.yaml",
            folder=config["data_location"],
            sample=samples,
            conda_env=conda_envs,
        ),
    )
    # print(final_list)
    return final_list


def get_final_output():
    """
    Input function of the pipeline, will retrieve all 'end' outputs
    """
    final_list = list()

    final_list.extend(
        expand(
            "{folder}/{sample}/plots/final_results/{sample}.txt",
            folder=config["data_location"],
            sample=samples,
        )
    )
    # print(config["scNOVA"])
    if config["scNOVA"] is True:
        # print("TOTO")
        final_list.extend(get_final_output_scnova())
    # from pprint import pprint
    # pprint(final_list)

    if config["breakpointR_only"] is True:
        final_list = list()

        final_list.extend(
            expand(
                "{folder}/{sample}/breakpointR/output/plots/breaksPlot.pdf",
                folder=config["data_location"],
                sample=samples,
            )
        )

    if config["whatshap_only"] is True:
        final_list = list()

        final_list.extend(
            expand(
                "{folder}/{sample}/haplotag/table/haplotag_counts_merged.tsv",
                folder=config["data_location"],
                sample=samples,
            )
        )
    final_list = return_config_output(final_list)

    # from pprint import pprint
    # pprint(final_list)

    return final_list


def get_final_output_scnova():
    """
    Input function of the pipeline, will retrieve all 'end' outputs
    """
    final_list = list()

    final_list.extend(
        expand(
            "{folder}/{sample}/plots/final_results/scNOVA_{sample}.txt",
            folder=config["data_location"],
            sample=samples,
        )
    )

    return final_list


def get_all_plots(wildcards):
    """
    Function to retrieve all the plots/stats/outputs produced during the pipeline
    """

    df = pd.read_csv(
        checkpoints.filter_bad_cells_from_mosaic_count.get(
            sample=wildcards.sample, folder=config["data_location"]
        ).output.info,
        skiprows=13,
        sep="\t",
    )

    # Skip sample entirely if less than 5 cells passed QC, to avoid downstream errors and meaningless outputs
    if df.shape[0] < 5:
        logger.warning(
            f"⚠️  [WARNING] Sample {wildcards.sample} has only {df.shape[0]} cell(s) passing QC (< 5) — skipping all downstream analysis."
        )
        return []

    dict_cells_nb_per_sample = {k: len(v) for k, v in cell_per_sample.items()}
    samples = list(dict_cells_nb_per_sample.keys())

    # QC Counts section
    l_outputs = list()

    tmp_l_divide_count_plots = [
        expand(
            "{folder}/{sample}/plots/counts/CountComplete.{plottype}.pdf",
            folder=config["data_location"],
            sample=sample,
            # plottype=["raw"],
            plottype=plottype_counts,
        )
        for sample in samples
    ]
    l_outputs.extend([sub_e for e in tmp_l_divide_count_plots for sub_e in e])

    if config["arbigent"] is True:
        l_outputs.extend(
            expand(
                "{folder}/{sample}/arbigent/regenotyper_allsamples_bulk/qc/lineplot_gts.pdf",
                folder=config["data_location"],
                sample=samples,
            )
        )

    # Add ploidy-specific outputs if ploidy estimation is enabled
    if config["ploidy"] is True:
        l_outputs.extend(
            expand(
                "{folder}/{sample}/plots/ploidy/{sample}.pdf",
                folder=config["data_location"],
                sample=wildcards.sample,
            ),
        )
        l_outputs.extend(
            expand(
                "{folder}/{sample}/ploidy/ploidy_summary.txt",
                folder=config["data_location"],
                sample=wildcards.sample,
            ),
        )

    # Always add SV calling and downstream outputs (regardless of ploidy setting)
    if config["arbigent"] is False:
        l_outputs.extend(
            [
                sub_e
                for e in [
                    expand(
                        "{folder}/{sample}/plots/sv_calls/{method}_filter{filter}/{chrom}.pdf",
                        folder=config["data_location"],
                        sample=wildcards.sample,
                        method=method,
                        chrom=config["chromosomes"],
                        filter=config["methods"][method]["filter"],
                    )
                    for method in config["methods"]
                ]
                for sub_e in e
            ]
        )

        # Complex section

        l_outputs.extend(
            [
                sub_e
                for e in [
                    expand(
                        "{folder}/{sample}/mosaiclassifier/complex/{method}_filter{filter}.tsv",
                        folder=config["data_location"],
                        sample=wildcards.sample,
                        method=method,
                        filter=config["methods"][method]["filter"],
                    )
                    for method in config["methods"]
                ]
                for sub_e in e
            ]
        )

    # scTRIP multiplot

    if config["scTRIP_multiplot"] == True:
        l_outputs.extend(
            expand(
                "{folder}/{sample}/plots/scTRIP_multiplot_aggr.ok",
                folder=config["data_location"],
                sample=wildcards.sample,
            )
        )

    # UCSC + IGV

    if config["genome_browsing_files_generation"] == True:
        l_outputs.extend(
            [
                sub_e
                for e in [
                    expand(
                        "{folder}/{sample}/plots/sv_calls/{method}_filter{filter}/{chrom}.pdf",
                        folder=config["data_location"],
                        sample=wildcards.sample,
                        method=method,
                        chrom=config["chromosomes"],
                        filter=config["methods"][method]["filter"],
                    )
                    for method in config["methods"]
                ]
                for sub_e in e
            ]
        )

    if config["breakpointR"] is True:
        l_outputs.extend(
            expand(
                "{folder}/{sample}/breakpointR/output/plots/breaksPlot.pdf",
                folder=config["data_location"],
                sample=wildcards.sample,
            )
        )

    # Stats section

    if config["arbigent"] is False:
        l_outputs.extend(
            expand(
                "{folder}/{sample}/stats/stats-merged.html",
                folder=config["data_location"],
                sample=wildcards.sample,
            ),
        )

    # Config and run summary sections. ancient(): the provenance handlers
    # rewrite them when the configuration changes (#143), which must not rerun
    # this rule.

    l_outputs.extend(
        ancient(f)
        for f in expand(
            [
                "{folder}/{sample}/config/config.yaml",
                "{folder}/{sample}/config/run_summary.txt",
            ],
            folder=config["data_location"],
            sample=wildcards.sample,
        )
    )

    # from pprint import pprint

    # pprint(l_outputs)
    return l_outputs


def publishdir_fct_mc(wildcards):
    """
    Function to generate a list of files and directories for backup.
    """

    list_files_to_copy = [
        e for e in get_all_plots(wildcards) if "publishdir_outputs_mc.ok" not in e
    ]

    # Expand the paths for files
    expanded_files = [
        expand(file_path, folder=config["data_location"], sample=wildcards.sample)
        for file_path in list_files_to_copy
    ]
    final_list = [sub_e for e in expanded_files for sub_e in e]
    # print(final_list)

    return final_list
