#!/usr/bin/env python
"""Build the reference matrix from all the regions, without DMR selection.

The input is the matrix of the reference samples merged by MERGE_SAMPLES: an
index column, the coordinates of the regions (``chr``, ``start``, ``end``) and
one column of beta values per sample, named ``<entity>_<n>-V``. The samples are
merged with an outer join, so a region can be missing in some samples. The
samples of each entity are collapsed into one column (mean or median of the
samples that cover the region), and the regions missing in all the samples of
an entity are removed, since the deconvolution tools do not accept missing
values.

The outputs have the same format as the reference matrices of the limma DMR
selection (test_DMR.R), so that they can be used in its place:
- reference_matrix.csv: a ``DMR`` column (``chr:start-end``) and one column per entity
- reference_matrix.tsv: ``chr``, ``start``, ``end`` and one column per entity

Author: Edoardo Giuili (edoardo.giuili@ugent.be)
"""

import argparse
import re
import sys

import pandas as pd

__version__ = "0.2"

COORDINATES = ["chr", "start", "end"]
# Suffix added to the entity of each reference sample in the samplesheet (e.g. 'Neutrophil_2-V')
SAMPLE_SUFFIX = re.compile(r"_\d+-V$")


def parse_arguments():
    """Parse the command line arguments."""
    parser = argparse.ArgumentParser(
        description="Collapse the reference samples per entity on all the regions."
    )
    parser.add_argument("-i", "--input", required=True, help="Merged matrix of the reference samples.")
    parser.add_argument(
        "-c",
        "--collapse_method",
        choices=["mean", "median"],
        default="mean",
        help="How to collapse the samples of each entity (default: mean).",
    )
    parser.add_argument(
        "-o", "--prefix", default="reference_matrix", help="Prefix of the output files."
    )
    parser.add_argument(
        "-v", "--version", action="version", version=f"%(prog)s {__version__}"
    )
    return parser.parse_args()


def collapse(df, method):
    """Collapse the sample columns per entity, keeping the entities in order of first appearance.

    The missing values are skipped: an entity is NA on a region only if none of its samples covers it.
    """
    entity_columns = {}
    for col in df.columns.drop(COORDINATES):
        entity_columns.setdefault(SAMPLE_SUFFIX.sub("", col), []).append(col)

    collapsed = {
        entity: df[cols].agg(method, axis=1, skipna=True) for entity, cols in entity_columns.items()
    }
    return pd.concat([df[COORDINATES], pd.DataFrame(collapsed)], axis=1)


def main():
    args = parse_arguments()

    df = pd.read_csv(args.input, index_col=0, low_memory=False)
    df = df.astype({"chr": str, "start": int, "end": int})
    print(f"Regions in the merged matrix of the reference samples: {len(df)}")
    partial = int(df.drop(columns=COORDINATES).isna().any(axis=1).sum())
    print(f"Regions missing in some reference samples: {partial}")

    reference = collapse(df, args.collapse_method)
    print(f"Entities ({args.collapse_method} of their samples): {', '.join(reference.columns.drop(COORDINATES))}")

    # The deconvolution tools do not accept missing values
    n_regions = len(reference)
    reference = reference.dropna().reset_index(drop=True)
    if n_regions > len(reference):
        print(f"Regions removed (missing in all the samples of an entity): {n_regions - len(reference)}")
    if reference.empty:
        sys.exit(
            "Error: no region left in the reference matrix. Check that the regions "
            "(--regions or --cgi_genome) overlap the CpGs of the reference samples of every entity, "
            "or relax --min_counts and --min_cpgs."
        )
    print(f"Regions retained in the reference matrix: {len(reference)}")

    reference.to_csv(f"{args.prefix}.tsv", sep="\t", index=False)

    regions = (
        reference["chr"] + ":" + reference["start"].astype(str) + "-" + reference["end"].astype(str)
    )
    reference.drop(columns=COORDINATES).rename(index=regions).rename_axis("DMR").to_csv(
        f"{args.prefix}.csv"
    )


if __name__ == "__main__":
    main()
