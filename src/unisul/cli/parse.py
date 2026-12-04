# src/unisul/cli/parse.py
"""
Argument parsing and configuration assembly for UNISUL.

This module builds the command-line interface (CLI), parses arguments,
and converts them into a structured `Config` object used by the pipeline.
It also injects runtime defaults that depend on the inferred project paths
(`unisul.cli.paths`).

Typical usage:
    ns = parse_cli(sys.argv[1:])
    ns = _apply_runtime_defaults(ns)
    cfg = build_config_from_namespace(ns)
"""

from __future__ import annotations

import argparse
import os
import shutil
import sys
from pathlib import Path
from typing import Any, List, Sequence

from unisul.cli import help_actions, paths
from unisul.cli.config import (
    CliCsb,
    CliFlow,
    CliInfo,
    CliInput,
    CliLimiter,
    CliOperators,
    CliPlacement,
    CliReadMapping,
    CliResources,
    CliSearchParams,
    CliSynteny,
    Config,
    PathsCfg,
)

# ---------------------------------------------------------------------------
# Utility routines
# ---------------------------------------------------------------------------


def dir_path(p: str) -> str:
    """Validate that `p` is an existing directory and return its absolute path.

    Args:
        p: Directory path provided by the user.

    Returns:
        Absolute path to the directory.

    Raises:
        argparse.ArgumentTypeError: If the directory does not exist.
    """
    ap = os.path.abspath(p)
    if not os.path.isdir(ap):
        raise argparse.ArgumentTypeError(f"directory does not exist: {p}")
    return ap


def file_path(p: str) -> str:
    """Validate that `p` is an existing filesystem path (file or directory).

    Args:
        p: File or directory path provided by the user.

    Returns:
        Absolute path to the file or directory.

    Raises:
        argparse.ArgumentTypeError: If the path does not exist.
    """
    ap = os.path.abspath(p)
    if not os.path.exists(ap):
        raise argparse.ArgumentTypeError(f"path does not exist: {p}")
    return ap


def path_str(p: str) -> str:
    """Validate that `p` is an existing filesystem path (file or directory).

    Args:
        p: File or directory path provided by the user.

    Returns:
        Absolute path to the file or directory.

    Raises:
        argparse.ArgumentTypeError: If the path does not exist.
    """
    return os.path.abspath(p)


def _list_from_csv_or_repeat(values: List[str]) -> List[str]:
    """Split CLI values by comma and flatten whitespace-separated lists.

    Supports both `-hmms A B C` and `-hmms A,B,C`.

    Args:
        values: Raw list of strings provided by argparse.

    Returns:
        A flattened list of items without empty entries.
    """
    out: List[str] = []
    for v in values or []:
        out.extend([p for p in v.split(",") if p])
    return out


# ---------------------------------------------------------------------------
# Main function: parse_arguments
# ---------------------------------------------------------------------------
class HelpFormatter(argparse.HelpFormatter):
    def __init__(self, prog):
        terminal_width = shutil.get_terminal_size(fallback=(120, 24)).columns

        super().__init__(
            prog,
            indent_increment=2,
            max_help_position=44,
            width=min(terminal_width, 140),
        )

    def _get_help_string(self, action):
        help_text = action.help or ""

        # Do not add defaults twice if already mentioned manually.
        if "default:" in help_text.lower() or "%(default)" in help_text:
            return help_text

        default = action.default

        # Hide uninformative defaults.
        if default in (None, False, argparse.SUPPRESS) or default == []:
            return help_text

        return f"{help_text} (default: %(default)s)"


def parse_arguments(*, show_all: bool = False) -> argparse.ArgumentParser:
    """Construct the top-level argument parser for UNISUL.

    The parser is organized into semantic groups (input, search, resources,
    synteny, CSB prediction, flow/limiters, operators, processing). If
    `show_all` is True, advanced/rarely used options are included in `--help`.

    Args:
        show_all: Include advanced options in help output.

    Returns:
        A fully configured `argparse.ArgumentParser` (no parsing yet).
    """

    never_show = False  # Always hide these arguments, because currently unused

    # ---- Argument groups ----
    parser = argparse.ArgumentParser(
        description=(
            "UNISUL: unified annotation of sulfur metabolism and taxonomic "
            "classification in genomes and metagenomes"
        ),
        epilog=(
            "Please cite: Tanabe TS, Dahl C. HMSS2: An advanced tool for the analysis of "
            "sulphur metabolism, including organosulphur compound transformation, in genome "
            "and metagenome assemblies. Mol Ecol Resour. 2023;23(8):1930-1945. doi:10.1111/1755-0998.13848"
        ),
        usage="unisul -f <genomes_dir> [options]\n       unisul --help-all",
        formatter_class=HelpFormatter,
    )

    # Input definition
    inputdef = parser.add_argument_group("Input data")
    inputdef.add_argument(
        "-f",
        dest="fasta_file_directory",
        type=dir_path,
        default=None,
        metavar="<directory>",
        help="Directory to be searched",
    )
    inputdef.add_argument(
        "-r",
        dest="result_files_directory",
        type=path_str,
        metavar="<directory>",
        default=None,
        help="Writable results parent directory",
    )
    inputdef.add_argument(
        "-c",
        "--cpus",
        "--cores",
        dest="cores",
        type=int,
        default=4,
        metavar="<int>",
        help="Allocated CPU cores" if show_all else argparse.SUPPRESS,
    )
    parser.add_argument(
        "-v",
        dest="verbose",
        type=int,
        default=1,
        choices=[0, 1, 2],
        help="Set logging level: 0=WARNING, 1=INFO, 2=DEBUG",
    )
    parser.add_argument(
        "--data-dir",
        dest="data_dir",
        type=path_str,
        default=None,
        metavar="PATH",
        help="UNISUL reference-data root (overrides UNISUL_DATA and saved config)",
    )
    parser.add_argument(
        "--help-all",
        action="store_true",
        help="Show all available options, including advanced parameters, and exit.",
    )

    # Search parameters
    parameters = parser.add_argument_group("Annotation parameters")
    parameters.add_argument(
        "--help-proteins",
        action=help_actions.ProteinAnnotationHelpAction,
        nargs=0,
        help="List available protein annotation modules, HMMs and package variants and exit",
    )
    parameters.add_argument(
        "-n",
        dest="name",
        type=str,
        default="project",
        metavar="<string>",
        help="Name new project" if never_show else argparse.SUPPRESS,
    )
    parameters.add_argument(
        "--add-module",
        dest="add_modules",
        action="append",
        default=[],
        metavar="MODULE@PACKAGE",
        help=(
            "Add an additional HMM module/package variant, e.g. "
            "--add-module redDsr@DiSuCy"
            if show_all
            else argparse.SUPPRESS
        ),
    )

    parameters.add_argument(
        "--replace-module",
        dest="replace_modules",
        action="append",
        default=[],
        metavar="MODULE@PACKAGE",
        help=(
            "Replace the selected/default variant of a module, e.g. "
            "--replace-module redDsr@DiSuCy"
            if show_all
            else argparse.SUPPRESS
        ),
    )
    parameters.add_argument(
        "--only-module",
        dest="only_modules",
        action="append",
        default=[],
        metavar="MODULE@PACKAGE",
        help=(
            "Use only the specified HMM module/package combinations, e.g. "
            "--only-module redDsr@DiSuCy"
            if show_all
            else argparse.SUPPRESS
        ),
    )
    parameters.add_argument(
        "--cut-type",
        dest="threshold_type",
        type=int,
        default=0,
        metavar="<int>",
        choices=[0, 1, 2, 3, 4],
        help="Choice of cutoff: 0 all cutoffs, 1 no trusted; 2 trusted only; 3 noise only; 4 global minimal only"
        if show_all
        else argparse.SUPPRESS,
    )
    parameters.add_argument(
        "--cut-score",
        dest="thrs_score",
        type=int,
        default=50,
        metavar="<int>",
        help="Global minimal score cutoff" if show_all else argparse.SUPPRESS,
    )
    parameters.add_argument(
        "--threshold-factor",
        dest="threshold_factor",
        type=float,
        default=1.0,
        metavar="<float>",
        help=(
            "Multiplicative factor applied to score thresholds"
            if show_all
            else argparse.SUPPRESS
        ),
    )

    parameters.add_argument(
        "--taxonomy",
        dest="taxonomy_file",
        type=file_path,
        default=None,
        metavar="<file>",
        help="Add taxonomy from this tab separated taxonomy file",
    )
    parameters.add_argument(
        "-s",
        dest="stage",
        type=int,
        default=0,
        choices=[0, 1, 2, 3, 4, 5, 6, 7, 8, 30, 31, 32, 33, 34, 35],
        help="Start at step" if never_show else argparse.SUPPRESS,
    )
    parameters.add_argument(
        "-x",
        dest="exit",
        type=int,
        default=99,
        choices=[0, 1, 2, 3, 4, 5, 6, 7, 8, 30, 31, 32, 33, 34, 35],
        help="Exit at step" if never_show else argparse.SUPPRESS,
    )

    parameters.add_argument(
        "--disable-reports",
        dest="disable_individual_reports",
        action="store_true",
        help="Disable individual reports, only bulk database"
        if show_all
        else argparse.SUPPRESS,
    )
    parameters.add_argument(
        "--optimized-cutoff-cross-check",
        dest="optimized_cutoff_cross_check",
        action="store_true",
        help="Use optimized cutoff for hit selection"
        if never_show
        else argparse.SUPPRESS,
    )

    # Synteny options
    # synteny = parser.add_argument_group("Synteny options")

    # Information on resources
    information = parser.add_argument_group("Information on resources")
    information.add_argument(
        "--stat-keywords",
        action="store_true",
        help="Print patterns for keyword naming" if never_show else argparse.SUPPRESS,
    )
    information.add_argument(
        "--stat-csb",
        action="store_true",
        help="Print automatically found csbs" if never_show else argparse.SUPPRESS,
    )
    information.add_argument(
        "--stat-genomes",
        action="store_true",
        help="Print taxonomy information from database"
        if never_show
        else argparse.SUPPRESS,
    )

    # Collinear syntenic block prediction
    csb = parser.add_argument_group("Collinear syntenic block detection")
    csb.add_argument(
        "-nt",
        dest="nucleotide_range",
        type=int,
        default=3500,
        metavar="<int>",
        help="Max. nucleotide distance to be considered syntenic genes"
        if show_all
        else argparse.SUPPRESS,
    )
    csb.add_argument(
        "-mc",
        dest="min_completeness",
        type=float,
        default=0.51,
        metavar="<float>",
        help="Minimal fraction of predefined csb to be recognized"
        if show_all
        else argparse.SUPPRESS,
    )
    csb.add_argument(
        "--disable-pathway-completion",
        dest="disable_synteny_completion",
        action="store_true",
        help="Disable the probability based completion of pathways"
        if show_all
        else argparse.SUPPRESS,
    )
    csb.add_argument(
        "-insertions",
        dest="insertions",
        type=int,
        default=1,
        metavar="<int>",
        help="Max. insertions in a csb" if never_show else argparse.SUPPRESS,
    )
    csb.add_argument(
        "-occurrence",
        dest="occurence",
        type=int,
        default=1,
        metavar="<int>",
        help="Min. number occurrences to be recognized as csb"
        if never_show
        else argparse.SUPPRESS,
    )
    csb.add_argument(
        "-min_csb_size",
        dest="min_csb_size",
        type=int,
        default=4,
        metavar="<int>",
        help="Min. number of genes in a csb before recognized"
        if never_show
        else argparse.SUPPRESS,
    )
    csb.add_argument(
        "-max_csb_size",
        dest="max_csb_size",
        type=int,
        default=50,
        metavar="<int>",
        help="Max. number of genes in a csb before recognized"
        if never_show
        else argparse.SUPPRESS,
    )
    csb.add_argument(
        "-max_gene_repeats",
        dest="max_domain_repeats",
        type=int,
        default=4,
        metavar="<int>",
        help="Maximum number of repeated genes in a csb."
        if never_show
        else argparse.SUPPRESS,
    )
    csb.add_argument(
        "-jaccard",
        dest="jaccard",
        type=float,
        default=0.0,
        metavar="<float>",
        help="Acceptable dissimilarity in jaccard clustering [0.0-1.0]"
        if never_show
        else argparse.SUPPRESS,
    )
    csb.add_argument(
        "-chunks",
        dest="glob_chunks",
        type=int,
        default=5000,
        metavar="<int>",
        help="Chunk size for parsing results from glob before entering into database"
        if never_show
        else argparse.SUPPRESS,
    )
    cross_check = parser.add_argument_group(
        "MMseqs reference sequence set comparison parameters"
    )
    cross_check.add_argument(
        "--max-seq-per-genome",
        dest="max_seqs_per_genome",
        type=int,
        default=4,
        metavar="<int>",
        help="Max. number of paralogs per genome forwarded to cross check via Diamond"
        if never_show
        else argparse.SUPPRESS,
    )
    cross_check.add_argument(
        "--diamond-speed",
        dest="diamond_speed_mode",
        type=str,
        choices=[
            "faster",
            "fast",
            "mid-sensitive",
            "more-sensitive",
            "very-sensitive",
            "ultra-sensitive",
        ],
        metavar="<mode>",
        default="fast",
        help=(
            "DIAMOND blastp speed mode "
            "[faster, fast, mid-sensitive, more-sensitive, "
            "very-sensitive, ultra-sensitive]"
        )
        if never_show
        else argparse.SUPPRESS,
    )
    cross_check.add_argument(
        "--refseq-ident",
        dest="refseq_identity",
        type=int,
        default=90,
        metavar="<int>",
        help="Minimal percent identity to reference sequence set cross check"
        if never_show
        else argparse.SUPPRESS,
    )
    cross_check.add_argument(
        "--disable-blast-cross-check",
        dest="bool_cross_check",
        action="store_false",
        help="Use Diamond blastp cross check for hit selection from reference sequences"
        if never_show
        else argparse.SUPPRESS,
    )
    cross_check.add_argument(
        "--disable-mmseqs-reference-assignment",
        dest="disable_mmseqs_reference_assignment",
        action="store_true",
        default=False,
        help=(
            "Skip MMseqs2 Ingroup/Outgroup reference classification, "
            "functional reassignment and MMseqs taxonomy for metagenomic ORFs"
        )
        if show_all
        else argparse.SUPPRESS,
    )
    cross_check.add_argument(
        "--disable-mmseqs-placement-reference",
        dest="disable_mmseqs_placement_reference",
        action="store_true",
        default=False,
        help="Do not use phylogenetic placement packages for MMseqs reference assignment"
        if show_all
        else argparse.SUPPRESS,
    )
    cross_check.add_argument(
        "--enable-mmseqs-refseq-reference",
        dest="enable_mmseqs_refseq_reference",
        action="store_true",
        default=False,
        help="Use complete RefSeq packages for MMseqs reference assignment"
        if show_all
        else argparse.SUPPRESS,
    )

    # ============================================================
    # Phylogenetic placement (EPA-ng) and metagenomic ORF detection
    # ============================================================

    placement = parser.add_argument_group(
        "EPA-ng phylogenetic placement of reads and protein sequences (recommended)"
    )
    placement.add_argument(
        "--help-placement",
        nargs=0,
        action=help_actions.PlacementPackageHelpAction,
        help="Show available phylogenetic placement packages and their protein types.",
    )
    placement.add_argument(
        "--placements",
        dest="placements",
        action="store_true",
        default=False,
        help=(
            "Enable phylogenetic placement of intermediate hits using EPA-ng "
            "followed by GAPPA classification."
        ),
    )
    placement.add_argument(
        "--placement-domains",
        dest="placement_domains",
        nargs="+",
        type=str,
        default=[],
        metavar="DOMAIN",
        help=(
            "Restrict placement to these domain types. Supplying this option "
            "automatically enables --placements. If --placements is used without "
            "--placement-domains, all available intermediate-hit domains are placed."
        )
        if show_all
        else argparse.SUPPRESS,
    )

    placement.add_argument(
        "--placement-threshold",
        dest="placement_threshold",
        type=float,
        default=0.75,
        metavar="<float>",
        help="Minimum likelihood weight ratio (LWR) for placement [0.0-1.0]"
        if show_all
        else argparse.SUPPRESS,
    )
    placement.add_argument(
        "--placement-lwr",
        dest="placement_lwr",
        type=float,
        default=0.95,
        metavar="<float>",
        help=("EPA-ng dynamic heuristic cumulative LWR threshold ")
        if show_all
        else argparse.SUPPRESS,
    )

    placement.add_argument(
        "--taxonomy-lwr",
        dest="taxonomy_lwr",
        type=float,
        default=0.7,
        metavar="<float>",
        help=(
            "Minimum accumulated likelihood weight ratio (aLWR) "
            "required for taxonomic assignment"
        )
        if show_all
        else argparse.SUPPRESS,
    )

    orfm = parser.add_argument_group(
        "Metagenomic ORF detection and classification (OrfM / PyHMMER / EPA-ng)"
    )

    orfm.add_argument(
        "--orf-min-length",
        dest="min_orf_length",
        type=int,
        default=96,
        metavar="<int>",
        help="Minimum ORF length in nucleotides (must be divisible by 3)"
        if show_all
        else argparse.SUPPRESS,
    )

    orfm.add_argument(
        "--orf-translation-table",
        dest="translation_table",
        type=int,
        default=11,
        metavar="<int>",
        help="Translation table used by OrfM" if show_all else argparse.SUPPRESS,
    )

    orfm.add_argument(
        "--orf-batch-size",
        dest="batch_size",
        type=int,
        default=1000000,
        metavar="<int>",
        help="Number of translated ORFs per PyHMMER batch"
        if show_all
        else argparse.SUPPRESS,
    )

    orfm.add_argument(
        "--orf-evalue",
        dest="evalue",
        type=float,
        default=1e-5,
        metavar="<float>",
        help="E-value cutoff for initial PyHMMER detection"
        if show_all
        else argparse.SUPPRESS,
    )

    # Read mapping workflow algorithm
    readmap = parser.add_argument_group("GraftM read detection and placement analysis")
    readmap.add_argument(
        "--help-graftM",
        action=help_actions.ReadMappingHelpAction,
        nargs=0,
        help="Explain GraftM read-mapping workflow and list available GPKG packages",
    )

    readmap.add_argument(
        "--read-mapping",
        dest="use_read_mapping",
        action="store_true",
        help="Enable read-mapping analysis for files located in the -f directory",
    )

    readmap.add_argument(
        "--gpkg-sets",
        nargs="+",
        dest="gpkg_sets",
        type=str,
        choices=sorted(
            [
                "Apr",
                "Qmo",
                "Asr",
                "Mcc",
                "Phs",
                "Ttr",
                "CS",
                "Aryl",
                "DHPS",
                "Taurine",
                "Isethionat",
                "DMS",
                "sHdr",
                "Dsr",
                "Sox",
                "Shy",
                "Sud",
                "Sor",
                "Soe",
                "SQ",
                "SQDG",
                "SQR",
            ]
        ),
        metavar="<set>",
        default=[],
        help=(
            "Select GPKG package sets (whitespace separated)"
            if show_all
            else argparse.SUPPRESS
        ),
    )

    readmap.add_argument(
        "--gpkg-packs",
        nargs="+",
        dest="gpkg_packs",
        type=str,
        default=[],
        metavar="",
        help=(
            "Select specific GPKG packages (whitespace separated)"
            if show_all
            else argparse.SUPPRESS
        ),
    )

    readmap.add_argument(
        "--rm-threads",
        dest="rm_threads",
        type=int,
        default=14,
        metavar="<int>",
        help="Number of threads to use for read mapping"
        if never_show
        else argparse.SUPPRESS,
    )

    readmap.add_argument(
        "--rm-evalue",
        dest="rm_evalue",
        type=float,
        default=1e-5,
        metavar="<float>",
        help="E-value threshold for homology search" if show_all else argparse.SUPPRESS,
    )

    readmap.add_argument(
        "--rm-placements-cutoff",
        dest="rm_placements_cutoff",
        type=float,
        default=0.75,
        metavar="<float>",
        help="Placement cutoff for phylogenetic placement."
        if show_all
        else argparse.SUPPRESS,
    )

    readmap.add_argument(
        "--rm-resolve-placements",
        dest="rm_resolve_placements",
        action="store_true",
        help="Resolve ambiguous phylogenetic placements"
        if show_all
        else argparse.SUPPRESS,
    )

    readmap.add_argument(
        "--rm-min-orf-length",
        dest="rm_min_orf_length",
        type=int,
        default=96,
        metavar="<int>",
        help="Minimum ORF length" if show_all else argparse.SUPPRESS,
    )

    readmap.add_argument(
        "--rm-restrict-read-length",
        dest="rm_restrict_read_length",
        type=int,
        default=None,
        metavar="<int>",
        help="Maximum read length" if show_all else argparse.SUPPRESS,
    )

    readmap.add_argument(
        "--rm-translation-table",
        dest="rm_translation_table",
        type=int,
        default=11,
        metavar="<int>",
        help="NCBI translation table to use" if show_all else argparse.SUPPRESS,
    )
    readmap.add_argument(
        "--ram-limit-min",
        dest="rm_ram_limit_min",
        type=float,
        default=0.0,
        metavar="<float>",
        help=("Use gpkg with at least minimum estimated RAM")
        if show_all
        else argparse.SUPPRESS,
    )

    readmap.add_argument(
        "--ram-limit-max",
        dest="rm_ram_limit_max",
        type=float,
        default=16.0,
        metavar="<float>",
        help=("Use gpkg with at less than estimated RAM. 0 means unlimited")
        if show_all
        else argparse.SUPPRESS,
    )

    # --- Interleaved FASTQ ---
    readmap.add_argument(
        "--interleaved",
        action="store_true",
        default=False,
        help=(
            "Treat input FASTQ files as interleaved reads "
            "(mutually exclusive with reverse pairs)."
        )
        if show_all
        else argparse.SUPPRESS,
    )

    # Work step regulation
    flow = parser.add_argument_group("Work step regulation")
    flow.add_argument(
        "-no_remove_intermediate",
        dest="use_remove_unassigned_intermediates",
        action="store_false",
        help="Remove intermediate hits without genetic context"
        if never_show
        else argparse.SUPPRESS,
    )
    flow.add_argument(
        "-no_remove_exclusion_singletons",
        dest="use_remove_exclusion_singletons",
        action="store_false",
        help="Remove genes that not occur as singletons"
        if never_show
        else argparse.SUPPRESS,
    )

    # Output operators / fetch
    operators = parser.add_argument_group("Output filtering and export")
    operators.add_argument(
        "--help-fetch",
        action=help_actions.FetchHelpAction,
        nargs=0,
        help="Explain how -fd and -fc are interpreted (AND/OR logic, brackets, combinations) and exit",
    )
    operators.add_argument(
        "--help-output",
        action=help_actions.FetchOutputHelpAction,
        nargs=0,
        help="Explain fetch output files (summary tables, FASTA outputs, graphs) and exit",
    )
    operators.add_argument(
        "-fl",
        dest="dataset_limit_lineage",
        type=str,
        metavar="<string>",
        choices=[
            "Superkingdom",
            "Phylum",
            "Class",
            "Ordnung",
            "Family",
            "Genus",
            "Species",
        ],
        help="Taxonomy level [Superkingdom,Phylum,Class,Ordnung,Family,Genus,Species]"
        if show_all
        else argparse.SUPPRESS,
    )
    operators.add_argument(
        "-ft",
        dest="dataset_limit_taxon",
        type=str,
        metavar="<string>",
        help="Taxonomic name e.g. Proteobacteria. Requires -fl"
        if show_all
        else argparse.SUPPRESS,
    )
    operators.add_argument(
        "-fg",
        nargs="+",
        dest="fetch_genomes",
        type=str,
        default=[],
        metavar="",
        help="Select only genomes with these identifiers (whitespace separated)"
        if show_all
        else argparse.SUPPRESS,
    )
    operators.add_argument(
        "-fd",
        nargs="+",
        dest="fetch_proteins",
        type=str,
        default=[],
        metavar="",
        help="Select only proteins with these domains (whitespace separated)",
    )
    operators.add_argument(
        "-fc",
        nargs="+",
        dest="fetch_csbs",
        type=str,
        default=[],
        metavar="",
        help="Select gene clusters encoding the given proteins (whitespace separated). The ':' without whitespace will be interpreted as logical OR",
    )
    operators.add_argument(
        "--fd-add-genomes",
        dest="fd_can_add_genomes",
        action="store_true",
        help="When -fc and -fd are combined, allow -fd to add genomes beyond the -fc selection."
        if show_all
        else argparse.SUPPRESS,
    )
    operators.add_argument(
        "-fnd",
        nargs="+",
        dest="exclude_domains",
        type=str,
        default=[],
        metavar="",
        help="Select gene cluster without these proteins (whitespace separated). The ':' without whitespace will be interpreted as logical OR"
        if show_all
        else argparse.SUPPRESS,
    )
    operators.add_argument(
        "-fk",
        nargs="+",
        dest="fetch_keywords",
        type=str,
        default=[],
        metavar="<list>",
        help="Select only proteins in gene cluster with this keyword (whitespace separated)"
        if never_show
        else argparse.SUPPRESS,
    )
    operators.add_argument(
        "-kc",
        dest="keywords_connector",
        type=str,
        default="OR",
        choices=["AND", "OR"],
        help="Select cluster with keywords connected by AND or OR"
        if never_show
        else argparse.SUPPRESS,
    )
    operators.add_argument(
        "-fm",
        nargs="+",
        dest="fetch_metagenomes",
        type=str,
        default=[],
        metavar="",
        help="Select only metagenomes with these identifiers (whitespace separated)",
    )
    operators.add_argument(
        "-fr",
        nargs="+",
        dest="fetch_reads",
        type=str,
        default=[],
        metavar="",
        help="Select reads assigned to these domain types (whitespace separated)",
    )
    operators.add_argument(
        "--disable-filters",
        dest="use_non_valid_hits",
        action="store_true",
        help="Fetch without noise hit filters",
    )
    operators.add_argument(
        "--fasta",
        dest="print_fasta",
        action="store_true",
        help="Print protein sequence fasta files for retrieved hits"
        if show_all
        else argparse.SUPPRESS,
    )
    operators.add_argument(
        "--print-graphs",
        dest="print_graphs",
        action="store_true",
        help="Print graphs for the selected output" if show_all else argparse.SUPPRESS,
    )
    operators.add_argument(
        "--graph-tax-levels",
        dest="graph_tax_levels",
        nargs="+",
        type=str,
        metavar="level",
        choices=[
            "Superkingdom",
            "Phylum",
            "Class",
            "Order",
            "Family",
            "Genus",
            "Species",
        ],
        default=["Phylum"],
        help=(
            "Taxonomic levels to summarize in graphs. Multiple selection is possible. "
            "[Superkingdom, Phylum, Class, Order, Family, Genus, Species]"
        )
        if show_all
        else argparse.SUPPRESS,
    )

    return parser


def parse_cli(argv: Sequence[str] | None = None) -> argparse.Namespace:
    """Parse CLI arguments and return the argparse namespace.

    If no arguments are supplied, the standard help is printed and the
    process exits successfully. If --help-all is present, the extended help
    is printed and the process exits.
    """
    argv = list(argv) if argv is not None else sys.argv[1:]
    show_all = "--help-all" in argv

    # Help actions read reference-data paths while argparse is still parsing.
    # Resolve --data-dir first so the option works regardless of its position.
    data_dirs = [
        argv[index + 1]
        for index, value in enumerate(argv[:-1])
        if value == "--data-dir" and not argv[index + 1].startswith("-")
    ]
    data_dirs.extend(
        value.partition("=")[2]
        for value in argv
        if value.startswith("--data-dir=")
    )
    if data_dirs and data_dirs[-1]:
        paths.refresh_paths(data_dir=data_dirs[-1], preserve_root=True)

    parser = parse_arguments(show_all=show_all)

    # No arguments -> show standard help and exit cleanly
    if not argv:
        parser.print_help()
        parser.exit(0)

    # --help-all -> show extended help and exit cleanly
    if show_all:
        parser.print_help()
        parser.exit(0)

    return parser.parse_args(argv)


def _s(ns: Any, name: str) -> str | None:
    """Fetch an attribute from `namespace` and coerce it to a filesystem string.

    Args:
        ns: Parsed argparse namespace.
        name: Attribute name to fetch.

    Returns:
        String path if present, otherwise `None`.
    """
    v = getattr(ns, name, None)
    return os.fspath(v) if v is not None else None


def _paths_cfg_from_paths_module() -> PathsCfg:
    """Map canonical paths into PathsCfg without repeating each path name."""
    path_fields = {
        "root": "ROOT_DIR",
        "bin": "BIN_DIR",
        "data": "DATA_DIR",
        "gpkg": "GPKG_DIR",
        "placement": "PLACEMENT_DIR",
        "hmms": "HMMS_DIR",
        "refseq": "REFSEQ_DIR",
        "results": "RESULTS_DIR",
        "package": "PACKAGE_DIR",
        "data_root": "DATA_ROOT",
    }
    return PathsCfg(
        **{
            name: str(getattr(paths, path_name))
            for name, path_name in path_fields.items()
        }
    )


def _discover_hmm_sets_from_data_dir(data_dir: str) -> list[str]:
    data_path = Path(data_dir)

    if not data_path.exists():
        return []

    hmm_sets = set()

    for p in data_path.iterdir():
        if not p.is_dir():
            continue

        name = p.name

        if "_" not in name:
            continue

        parts = name.split("_")

        # alles nach dem Prefix sammeln
        for element in parts[1:]:
            if element:
                hmm_sets.add(element)

    return sorted(hmm_sets)


def build_config_from_namespace(ns) -> Config:
    """Assemble the high-level `Config` object from parsed arguments.

    This function maps argparse fields into structured dataclasses grouped
    by concern (input, search params, resources, synteny, info, CSB, flow,
    limiters, operators, processing). Path defaults are injected from
    `unisul.cli.paths` when missing.

    Args:
        ns: Argparse namespace produced by `parse_cli` / `_apply_runtime_defaults`.

    Returns:
        A validated `Config` instance ready for the pipeline.

    Raises:
        ValueError: If semantic constraints are violated.
        FileNotFoundError: If required project directories are missing during validation.
    """
    paths_cfg = _paths_cfg_from_paths_module()

    # ---------- CLI-Blöcke ----------
    cli_input = CliInput(
        fasta_file_directory=_s(ns, "fasta_file_directory"),
        score_threshold_file=_s(ns, "score_threshold_file")
        or os.path.join(paths_cfg.data, "Thresholds"),
        library=_s(ns, "library") or paths_cfg.hmms,
        result_files_directory=_s(ns, "result_files_directory") or paths_cfg.results,
        cores=int(getattr(ns, "cores", 4)),
        verbose=int(getattr(ns, "verbose", 1)),
    )

    cli_params = CliSearchParams(
        threshold_type=int(getattr(ns, "threshold_type", 1)),
        thrs_score=float(getattr(ns, "thrs_score", 50)),
        threshold_factor=float(getattr(ns, "threshold_factor", 1.0)),
        taxonomy_file=_s(ns, "taxonomy_file") or str(paths.TAXONOMY_FILE),
        refseq_identity=int(getattr(ns, "refseq_identity", 90)),
        name=getattr(ns, "name", "project"),
        stage=int(getattr(ns, "stage", 0)),
        exit=int(getattr(ns, "exit", 10)),
    )

    cli_resources = CliResources(
        resource_metadata=_s(ns, "resource_metadata")
        or str(paths.SRC_FILE_RESOURCE_METADATA),
        add_modules=list(getattr(ns, "add_modules", [])),
        replace_modules=list(getattr(ns, "replace_modules", [])),
        only_modules=list(getattr(ns, "only_modules", [])),
        disable_individual_reports=bool(
            getattr(ns, "disable_individual_reports", False)
        ),
        max_seqs_per_genome=int(getattr(ns, "max_seqs_per_genome", 4)),
        diamond_speed_mode=str(getattr(ns, "diamond_speed_mode", "faster")),
        bool_cross_check=bool(getattr(ns, "bool_cross_check", True)),
        optimized_cutoff_cross_check=bool(
            getattr(ns, "optimized_cutoff_cross_check", False)
        ),
    )

    cli_synteny = CliSynteny(
        patterns_file=_s(ns, "patterns_file")
        or os.path.join(paths_cfg.data, "Patterns"),
        cooccurrence_file=_s(ns, "cooccurrence_file")
        or os.path.join(paths_cfg.data, "Cooccurrence"),
        plausibility_models=_s(ns, "plausibility_models")
        or os.path.join(paths_cfg.data, "Plausibility_models.jsonl"),
        exclusion_singletons=_s(ns, "exclusion_singletons")
        or os.path.join(paths_cfg.data, "Exclusion_singletons"),
        min_completeness=float(getattr(ns, "min_completeness", 0.5)),
        glob_chunks=int(getattr(ns, "glob_chunks", 5000)),
    )

    cli_info = CliInfo(
        stat_keywords=bool(getattr(ns, "stat_keywords", False)),
        stat_csb=bool(getattr(ns, "stat_csb", False)),
        stat_genomes=bool(getattr(ns, "stat_genomes", False)),
        metabolic_information=_s(ns, "metabolism_information"),
    )

    cli_csb = CliCsb(
        nucleotide_range=int(getattr(ns, "nucleotide_range", 3500)),
        insertions=int(getattr(ns, "insertions", 1)),
        occurence=int(getattr(ns, "occurence", 1)),
        min_csb_size=int(getattr(ns, "min_csb_size", 4)),
        max_csb_size=int(getattr(ns, "max_csb_size", 50)),
        max_domain_repeats=int(getattr(ns, "max_domain_repeats", 4)),
        jaccard=float(getattr(ns, "jaccard", 0.0)),
    )
    cli_limiter = CliLimiter(
        dataset_limit_lineage=getattr(ns, "dataset_limit_lineage", None),
        dataset_limit_taxon=getattr(ns, "dataset_limit_taxon", None),
        dataset_limit_proteins=getattr(ns, "dataset_limit_proteins", "0"),
        dataset_limit_keywords=getattr(ns, "dataset_limit_keywords", "0"),
        dataset_divide_sign=getattr(ns, "dataset_divide_sign", "."),
    )

    placement_domains = list(dict.fromkeys(getattr(ns, "placement_domains", []) or []))
    placements = bool(
        getattr(ns, "placements", False) or placement_domains or _needs_stage_30(ns)
    )

    cli_placement = CliPlacement(
        placements=placements,
        disable_placement=not placements,
        disable_mmseqs_reference_assignment=bool(
            getattr(ns, "disable_mmseqs_reference_assignment", False)
        ),
        disable_mmseqs_placement_reference=bool(
            getattr(ns, "disable_mmseqs_placement_reference", False)
        ),
        disable_mmseqs_refseq_reference=bool(
            getattr(ns, "disable_mmseqs_refseq_reference", False)
        ),
        placement_domains=placement_domains,
        placement_threshold=float(getattr(ns, "placement_threshold", 0.75)),
        placement_lwr=float(getattr(ns, "placement_lwr", 0.95)),
        taxonomy_lwr=float(getattr(ns, "taxonomy_lwr", 0.7)),
        min_orf_length=int(getattr(ns, "min_orf_length", 96)),
        translation_table=int(getattr(ns, "translation_table", 11)),
        batch_size=int(getattr(ns, "batch_size", 1000000)),
        evalue=float(getattr(ns, "evalue", 1e-5)),
    )
    cli_readmap = CliReadMapping(
        use_read_mapping=bool(getattr(ns, "use_read_mapping", False)),
        gpkg_sets=list(getattr(ns, "gpkg_sets", [])),
        gpkg_packs=list(getattr(ns, "gpkg_packs", [])),
        threads=ns.rm_threads,
        evalue=ns.rm_evalue,
        placements_cutoff=ns.rm_placements_cutoff,
        resolve_placements=bool(getattr(ns, "rm_resolve_placements", False)),
        min_orf_length=ns.rm_min_orf_length,
        restrict_read_length=ns.rm_restrict_read_length,
        translation_table=ns.rm_translation_table,
        ram_limit_max=ns.rm_ram_limit_max,
        ram_limit_min=ns.rm_ram_limit_min,
        interleaved=bool(getattr(ns, "interleaved", False)),
        ram_profile_file=ns.ram_profile_file or paths_cfg.gpkg,
    )

    cli_flow = CliFlow(
        redo_taxonomy=bool(getattr(ns, "redo_taxonomy", False)),
        disable_synteny_completion=bool(getattr(ns, "use_synteny_completion", True)),
        use_remove_unassigned_intermediates=bool(
            getattr(ns, "use_remove_unassigned_intermediates", True)
        ),
        use_remove_exclusion_singletons=bool(
            getattr(ns, "use_remove_exclusion_singletons", True)
        ),
    )

    cli_ops = CliOperators(
        fetch_genomes=list(getattr(ns, "fetch_genomes", [])),
        fetch_proteins=list(getattr(ns, "fetch_proteins", [])),
        fetch_csbs=list(getattr(ns, "fetch_csbs", [])),
        fetch_not_csb_with_these_domains=list(getattr(ns, "exclude_domains", [])),
        fetch_metagenomes=list(getattr(ns, "fetch_metagenomes", [])),
        fetch_reads=list(getattr(ns, "fetch_reads", [])),
        fetch_keywords=list(getattr(ns, "fetch_keywords", [])),
        fd_can_add_genomes=ns.fd_can_add_genomes,
        keywords_connector=getattr(ns, "keywords_connector", "OR"),
        print_fasta=getattr(ns, "print_fasta", False),
        print_graphs=bool(getattr(ns, "print_graphs", False)),
        use_non_valid_hits=bool(getattr(ns, "use_non_valid_hits", True)),
        graph_tax_levels=list(getattr(ns, "graph_tax_levels", ["Phylum"])),
    )

    cfg = Config(
        paths=paths_cfg,
        cli_input=cli_input,
        cli_params=cli_params,
        cli_resources=cli_resources,
        cli_synteny=cli_synteny,
        cli_info=cli_info,
        cli_csb=cli_csb,
        cli_readmap=cli_readmap,
        cli_placement=cli_placement,
        cli_flow=cli_flow,
        cli_ops=cli_ops,
        cli_limiter=cli_limiter,
    )
    cfg.validate()
    return cfg


def _needs_stage_30(ns: argparse.Namespace) -> bool:
    """Detect FASTQ input for automatic Stage 30 selection."""

    input_dir = getattr(ns, "fasta_file_directory", None)

    if not input_dir:
        return False

    root = Path(input_dir)

    return any(
        p.name.endswith((".fastq", ".fastq.gz")) for p in root.rglob("*") if p.is_file()
    )


def _needs_stage_50(ns: argparse.Namespace) -> bool:
    """Determine whether stage 50 (read mapping redo) must be forced.

    Returns:
        True if read mapping was requested.
    """
    return bool(getattr(ns, "use_read_mapping", False))


def _needs_stage_100(ns: argparse.Namespace) -> bool:
    """Force stage 100 when user requests taxonomy add/update only.

    Rule:
      - taxonomy_file is provided AND
      - result_files_directory is provided AND
      - fasta_file_directory is NOT provided
    """
    taxonomy_file = getattr(ns, "taxonomy_file", None)
    results_dir = getattr(ns, "result_files_directory", None)
    fasta_dir = getattr(ns, "fasta_file_directory", None)

    return bool(taxonomy_file) and bool(results_dir) and not bool(fasta_dir)


def _needs_stage_101(ns: argparse.Namespace) -> bool:
    """Determine whether stage 101 is required for dataset/output/processing.

    Stage 101 is used for database fetch operations and FASTA/alignment utilities.

    Returns:
        True if any fetch/output/processing option has been requested.
    """
    # Fetch from database
    fetch_requested = any(
        [
            bool(getattr(ns, "fetch_genomes", [])),
            bool(getattr(ns, "fetch_proteins", [])),
            bool(getattr(ns, "fetch_csbs", [])),
            bool(getattr(ns, "fetch_keywords", [])),
            bool(getattr(ns, "fetch_metagenomes", [])),
            bool(getattr(ns, "fetch_reads", [])),
            bool(getattr(ns, "dataset_limit_lineage", None)),
            bool(getattr(ns, "dataset_limit_taxon", None)),
            getattr(ns, "dataset_limit_proteins", "0") not in (None, "0"),
            getattr(ns, "dataset_limit_keywords", "0") not in (None, "0"),
        ]
    )

    # Modify fasta/alignment files
    processing_requested = any(
        [
            bool(getattr(ns, "merge_fasta", None)),
            bool(getattr(ns, "filter_fasta", None)),  # list mit ["FILE","MIN","MAX"]
            bool(getattr(ns, "concat_alignment", None)),
            bool(getattr(ns, "add_taxonomy", None)),  # -add_taxonomy_to_alignment
            bool(getattr(ns, "add_genomic_context", None)),
            bool(getattr(ns, "create_type_range_dataset", None)),
            bool(getattr(ns, "create_gene_cluster_dataset", None)),
        ]
    )

    return fetch_requested or processing_requested


def _apply_runtime_defaults(ns: argparse.Namespace) -> argparse.Namespace:
    """Inject runtime defaults for paths and normalize the `stage`.

    This runs *after* parsing to avoid triggering argparse validators on
    non-existent files that are meant to be created later. It also forces
    `stage=100` or `stage=101` when the requested actions require it.

    Args:
        ns: Parsed argparse namespace.

    Returns:
        The mutated namespace with defaults applied and stage normalized.
    """

    # 1) default paths for undefined argparse paths
    def _set_default(attr: str, value: str) -> None:
        v = getattr(ns, attr, None)
        if v is None or (isinstance(v, str) and v.strip() == ""):
            setattr(ns, attr, value)

    _set_default("score_threshold_file", str(paths.SRC_FILE_THRESHOLDS))
    _set_default("library", str(paths.SRC_FILE_HMM_LIBRARY))
    _set_default("patterns_file", str(paths.SRC_FILE_PATTERNS))
    _set_default("cooccurrence_file", str(paths.SRC_FILE_COOCCURRENCE))
    _set_default("plausibility_models", str(paths.SRC_FILE_PLAUSIBILITY_MODELS))
    _set_default("exclusion_singletons", str(paths.SRC_FILE_EXCLUSION_SINGLETONS))
    _set_default("metabolism_information", str(paths.SRC_FILE_METABOLISM_INFORMATION))
    _set_default("result_files_directory", str(paths.RESULTS_DIR))
    _set_default("ram_profile_file", str(paths.SRC_FILE_GPKG_RAM_INFORMATION))

    # Stage normalization
    raw_stage = getattr(ns, "stage", None)
    try:
        normalized_stage = int(raw_stage) if raw_stage is not None else 0
    except Exception:
        normalized_stage = 0
    # clamp 0..5
    if normalized_stage < 0:
        normalized_stage = 0
    if normalized_stage > 50:
        normalized_stage = 50

    if _needs_stage_100(ns):
        # Required for redo taxonomy command
        setattr(ns, "stage", 100)
    elif _needs_stage_101(ns):
        # Required for all dataset, output and processing commands
        setattr(ns, "stage", 101)
    elif _needs_stage_50(ns):
        # Required for read-mapping workflow with graftM
        setattr(ns, "stage", 50)
    elif normalized_stage == 0 and _needs_stage_30(ns):
        # Required for read-mapping workflow without graftM
        setattr(ns, "stage", 30)
    else:
        setattr(ns, "stage", normalized_stage)

    return ns


def parse_to_config(argv: list[str] | None = None) -> Config:
    """Convenience wrapper: parse arguments, apply defaults, and build `Config`.

    Args:
        argv: Optional CLI arguments; defaults to `sys.argv[1:]`.

    Returns:
        A fully validated `Config` object.
    """
    namespace = parse_cli(argv)
    if getattr(namespace, "data_dir", None) is not None:
        paths.refresh_paths(
            data_dir=namespace.data_dir,
            preserve_root=True,
        )
    namespace = _apply_runtime_defaults(namespace)
    config = build_config_from_namespace(namespace)

    return config


"""
Hier werden die Argumente von argparse bzw die default werte dieser Argumente addiert
Danach werden die default Argumente der Laufzeit hinzugefügt. Das betrifft Dateien, die
unter Umständen noch nicht vorhanden sind und daher nicht im Argparse auftauchen können
"""
