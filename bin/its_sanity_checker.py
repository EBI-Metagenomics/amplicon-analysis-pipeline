#!/usr/bin/env python
# -*- coding: utf-8 -*-

# Copyright 2025 EMBL - European Bioinformatics Institute
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
# http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Sanity check whether a potential ITS result isn't just a different marker gene.

A run+target passes a test if ITSoneDB or UNITE passes it:

- tax assignment count: at least `count_threshold` reads have an assignment;
- mapping proportion: at least `mapping_threshold` of the candidate ITS reads have an assignment;
- rank proportion: at least `rank_threshold` of the assignments go below kingdom, and the
  database also passes the tax assignment count test.

A missing database counts as one with no assignments.
"""

import json
import logging
from dataclasses import dataclass

import click
import pandas as pd

logging.basicConfig(
    level=logging.INFO, format="%(levelname)s:%(asctime)s:%(funcName)s:%(message)s"
)
logger = logging.getLogger(__name__)

# An assignment with a phylum goes below kingdom
BELOW_KINGDOM_RANK = "p__"


@dataclass
class DbStats:
    assignments: int  # MAPseq lines, one per assigned read
    mapping_proportion: float  # assignments / candidate ITS reads
    below_kingdom_proportion: float  # share of assignments with a phylum


def count_fasta_records(path: str) -> int:
    with open(path) as f:
        return sum(line.startswith(">") for line in f)


def db_stats(mseq: str | None, its_reads: int) -> DbStats:
    if mseq is None:
        taxa = pd.Series(dtype=str)
    else:
        taxa = pd.read_csv(
            mseq, sep=r"\s+", comment="#", header=None, usecols=[12], names=["taxon"]
        )["taxon"]
    assignments = len(taxa)
    if assignments == 0:
        # 0.0 and 0 (not 0.0) are what the published outputs have always contained
        return DbStats(0, 0.0, 0)
    mapping = assignments / its_reads if its_reads else 0.0
    below_kingdom = int(taxa.str.contains(BELOW_KINGDOM_RANK, regex=False).sum()) / assignments
    return DbStats(assignments, mapping, below_kingdom)


def sanity_check(
    stats: dict[str, DbStats],
    its_reads: int,
    count_threshold: int,
    mapping_threshold: float,
    rank_threshold: float,
) -> dict:
    """Run the three tests. Keys and their order are the published output schema."""
    itsonedb, unite = stats["ITSoneDB"], stats["UNITE"]
    return {
        "tax_assignment_count_test": any(
            s.assignments >= count_threshold for s in stats.values()
        ),
        "mapping_proportion_test": any(
            s.mapping_proportion >= mapping_threshold for s in stats.values()
        ),
        "rank_proportion_test": any(
            s.below_kingdom_proportion >= rank_threshold
            and s.assignments >= count_threshold
            for s in stats.values()
        ),
        "rrna_readcount": its_reads,
        "itsonedb_linecount": itsonedb.assignments,
        "unite_linecount": unite.assignments,
        "itsonedb_reads_mapping": itsonedb.mapping_proportion,
        "unite_reads_mapping": unite.mapping_proportion,
        "itsone_ranks_below_kingdom": itsonedb.below_kingdom_proportion,
        "unite_ranks_below_kingdom": unite.below_kingdom_proportion,
    }


@click.command(short_help="Sanity check whether a potential ITS result isn't just a different marker gene")
@click.option("--itsonedb_mseq", type=click.Path(exists=True, dir_okay=False), help="MAPseq output against ITSoneDB")
@click.option("--unite_mseq", type=click.Path(exists=True, dir_okay=False), help="MAPseq output against UNITE")
@click.option("--its_reads", required=True, type=click.Path(exists=True, dir_okay=False), help="FASTA of candidate ITS reads (SSU/LSU/5.8S masked)")
@click.option("-p", "--output_prefix", required=True, help="Output file prefix, also written as the run ID")
@click.option("-t", "--tax_assignment_count_test_threshold", type=int, default=1000, show_default=True)
@click.option("-m", "--mapping_proportion_test_threshold", type=float, default=0.50, show_default=True)
@click.option("-r", "--rank_proportion_test_threshold", type=float, default=0.50, show_default=True)
def its_sanity_checker(
    itsonedb_mseq: str | None,
    unite_mseq: str | None,
    its_reads: str,
    output_prefix: str,
    tax_assignment_count_test_threshold: int,
    mapping_proportion_test_threshold: float,
    rank_proportion_test_threshold: float,
) -> None:
    """Writes <prefix>_its_sanity_check.json and <prefix>_its_sanity_check_mqc.tsv (for MultiQC)."""
    its_read_count = count_fasta_records(its_reads)
    logger.info("Candidate ITS reads: %d", its_read_count)

    stats = {}
    for db, mseq in [("ITSoneDB", itsonedb_mseq), ("UNITE", unite_mseq)]:
        if mseq is None:
            logger.warning("%s is missing from the inputs, will treat it as an empty MAPseq result", db)
        stats[db] = db_stats(mseq, its_read_count)
        logger.info("%s: %s", db, stats[db])

    results = sanity_check(
        stats,
        its_read_count,
        tax_assignment_count_test_threshold,
        mapping_proportion_test_threshold,
        rank_proportion_test_threshold,
    )
    for test in ["tax_assignment_count_test", "mapping_proportion_test", "rank_proportion_test"]:
        logger.info("%s: %s", test, "PASSED" if results[test] else "FAILED")

    with open(f"{output_prefix}_its_sanity_check.json", "w") as f:
        json.dump([results | {"run": output_prefix}], f, indent=2)

    with open(f"{output_prefix}_its_sanity_check_mqc.tsv", "w") as f:
        f.write("\t".join(["run", *results]) + "\n")
        f.write("\t".join([output_prefix, *map(str, results.values())]) + "\n")


if __name__ == "__main__":
    its_sanity_checker()
