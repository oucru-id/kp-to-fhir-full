
import json
import subprocess
import sys
from pathlib import Path

import pytest

from kpfhir_genomic import with_cgmlst_check

SCRIPT = Path(__file__).resolve().parents[1] / "bin" / "assembly_qc.py"
KLEBORATE_HEADER = ("strain\tenterobacterales__species__species\tenterobacterales__species__species_match\t"
                    "general__contig_stats__contig_count\tgeneral__contig_stats__N50\t"
                    "general__contig_stats__total_size\tklebsiella_pneumo_complex__mlst__ST\n")


def run_qc(tmp_path, *args):
    out = tmp_path / "qc.json"
    subprocess.run([sys.executable, SCRIPT, "--sample_id", "S1", *map(str, args), "--output", out], check=True)
    return json.loads(out.read_text())


def kleborate(tmp_path, species="Klebsiella pneumoniae", match="strong", contigs=80, size=5_500_000):
    table = tmp_path / "kleborate.txt"
    table.write_text(KLEBORATE_HEADER + f"S1\t{species}\t{match}\t{contigs}\t150000\t{size}\tST11\n")
    return table


@pytest.mark.parametrize("coverage,polishing,status", [
    ("64.2", "polished", "PASS"),
    ("11.4", "polished", "WARNING"),
    ("64.2", "failed", "FAIL"),
    ("11.4", "failed", "FAIL"),
])
def test_nanopore_status(tmp_path, coverage, polishing, status):
    qc = run_qc(tmp_path, "--platform", "ont", "--coverage", coverage, "--min_coverage", 30, "--polishing", polishing)
    assert qc["status"] == status


def test_illumina_coverage_comes_from_fastp(tmp_path):
    fastp = tmp_path / "fastp.json"
    fastp.write_text(json.dumps({"summary": {"after_filtering": {"total_bases": 110_000_000}}}))
    qc = run_qc(tmp_path, "--platform", "illumina", "--fastp_json", fastp, "--genome_size_bp", 5_500_000,
                "--min_coverage", 30, "--polishing", "polished", "--polishing_tool", "pilon",
                "--kleborate", kleborate(tmp_path))
    assert qc["estimated_coverage"] == 20.0
    assert qc["coverage_status"] == "LOW"
    assert qc["status"] == "WARNING"


def test_submitted_assembly_has_no_read_coverage(tmp_path):
    qc = run_qc(tmp_path, "--platform", "fasta", "--kleborate", kleborate(tmp_path))
    assert qc["coverage_status"] == "NOT APPLICABLE"
    assert qc["polishing"] is None
    assert qc["assembly"]["total_size"] == 5_500_000
    assert qc["status"] == "PASS"


@pytest.mark.parametrize("fields,status,message", [
    ({"size": 8_100_000}, "FAIL", "above 6.4 Mb"),
    ({"size": 3_900_000}, "FAIL", "below 4.9 Mb"),
    ({"contigs": 1500}, "FAIL", "1500 contigs"),
    ({"species": "Escherichia coli"}, "FAIL", "not K. pneumoniae"),
    ({"species": "Klebsiella quasipneumoniae subsp. similipneumoniae"}, "WARNING", "species complex"),
    ({"match": "weak"}, "WARNING", "weak species match"),
    ({"species": "-"}, "WARNING", "species could not be determined"),
])
def test_assembly_and_species_checks(tmp_path, fields, status, message):
    qc = run_qc(tmp_path, "--platform", "fasta", "--kleborate", kleborate(tmp_path, **fields))
    assert qc["status"] == status
    assert any(message in w for w in qc["warnings"])


def test_low_cgmlst_call_rate_fails_the_sample():
    qc = {"status": "PASS", "warnings": []}
    checked = with_cgmlst_check(qc, {"percentage": 71.5}, 90)
    assert checked["status"] == "FAIL"
    assert checked["cgmlst_call_rate"] == 71.5
    assert "cgMLST call rate 71.5% is below 90%" in checked["warnings"]
    assert with_cgmlst_check(qc, {"percentage": 95.4}, 90)["status"] == "PASS"
