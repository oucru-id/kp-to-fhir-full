# KP Genomics to FHIR Pipeline (KPtoFHIR)

A Nextflow pipeline for *Klebsiella pneumoniae* genomic analysis from raw reads or assemblies. It
assembles the genome, then reports:
- [Kleborate](https://github.com/klebgenomics/Kleborate) typing: MLST, K and O loci, virulence
  and resistance genes;
- the plasmid or chromosomal location of the resistance genes
  ([MOB-suite](https://github.com/phac-nml/mob-suite));
- [chewBBACA](https://github.com/B-UMMI/chewBBACA) cgMLST.

The results are HL7 FHIR R4 resources conforming to the
[Genomics Reporting IG 3.0.0](https://hl7.org/fhir/uv/genomics-reporting/STU3/).

## Key features

- **Three kinds of input**:
  - Illumina paired-end reads, assembled with fastp, SPAdes and Pilon.
  - Oxford Nanopore reads, assembled with chopper, NanoPlot, Flye and medaka.
  - Finished assemblies (`fasta`), which go straight to typing.
- **Kleborate 3 typing**:
  - MLST, capsule (K) and O loci, virulence loci and Kleborate's virulence and resistance scores.
  - Acquired resistance genes and point mutations, and a predicted 12-drug susceptibility panel.
  - An overall resistance classification: CRE, XDR, ESBL, AmpC, MDR and others.
- **Plasmid analysis**:
  - MOB-suite reconstructs the plasmids, giving replicon, relaxase, mobility and cluster for each.
  - Every resistance gene is placed on a plasmid, the chromosome, or reported as unresolved.
  - A cross-sample plasmid-sharing table.
- **cgMLST** with chewBBACA and the cgMLST.org *K. pneumoniae* sensu lato scheme (2,358 loci).
- **QC**:
  - FastQC and fastp (Illumina) or NanoPlot (ONT), collected in MultiQC.
  - Assembly QC for every sample: species, assembly length, contig count, cgMLST call rate and
    read coverage, carried into the FHIR report.
- **PHI-free genomic FHIR by default**:
  - The genomic report refers to the patient by id only.
  - Clinical resources are built in a separate, optional step and joined to the genomic report in
    a third step.
- **Two FHIR profiles**:
  - `generic` (default): plain HL7 Genomics Reporting.
  - `satusehat`: output for the Indonesian SATUSEHAT
    platform.

## Requirements

You need [Nextflow](https://www.nextflow.io/) ≥ 25.04 and **one** of the following. On 26.04, use
26.04.2 or later.

| Profile | Provides the tools via |
|---|---|
| `-profile docker` (or `podman`) | pinned [BioContainers](https://biocontainers.pro/) images |
| `-profile singularity` (or `apptainer`) | the same images, e.g. on HPC |
| `-profile conda` (or `mamba`) | pinned bioconda / conda-forge packages |
| none | tools already on `PATH` |

Notes for container runs:
- The Python image has no `openpyxl`, so give `.xlsx` clinical metadata as CSV, or use
  `-profile conda`.
- medaka runs on the CPU in containers. It retries on the CPU if GPU inference fails.
- medaka downloads its model (`--medaka_model`) on first use in each task, so Nanopore samples
  need internet access.

## Quick start

```bash
git clone https://github.com/oucru-id/kp-to-fhir-full.git
cd kp-to-fhir-full

nextflow run . -profile test_stub -stub-run   # wiring only, no tools needed
nextflow run . -profile test,docker           # HS11286 (ST11, KPC-2) RefSeq assembly, downloaded at run time
```

## Input

### Samplesheet (recommended)

```csv
sample,platform,fastq_1,fastq_2,fasta
KP0001,illumina,/data/KP0001_R1.fastq.gz,/data/KP0001_R2.fastq.gz,
KP0002,ont,/data/KP0002.fastq.gz,,
KP0003,fasta,,,/data/KP0003.fasta
```

```bash
nextflow run oucru-id/kp-to-fhir-full -r v2.0.1 -profile docker --input samplesheet.csv --outdir results
```

Sample ids:
- may use letters, digits, `.`, `_` and `-`, up to 40 characters;
- should be laboratory accessions, not national ID numbers, because they appear in the PHI-free
  genomic output.

A `fasta` sample may be gzipped and may be a URL. It skips assembly and read QC.

### Folder

```bash
nextflow run . -profile docker --reads_dir /data/NGS
```

The folder files must be named `<id>_1_illumina.fastq.gz` / `<id>_2_illumina.fastq.gz` or
`<id>_ont.fastq.gz`.

### Databases

- **MOB-suite.** The database is about 3 GB. Give an initialised one with `--mobsuite_db <dir>`.
  Otherwise `mob_init` downloads it once into `--mobsuite_db_cache` (default `db/mob_suite`).
  `--plasmid_analysis false` skips the plasmid step.
- **cgMLST.** cgMLST runs only with `--cgmlst_schema <dir>`. To build the schema:

  ```bash
  tools/cgmlst/fetch_schema.sh db/cgmlst_schema    # cgMLST.org scheme 2187931 via chewBBACA PrepExternalSchema
  ```

  chewBBACA adds inferred alleles to the schema in place, so keep one copy per
  analysis series.

## FHIR output

The output has three layers:

| Step | Output | Contains |
|---|---|---|
| genomic (always) | `fhir/genomic/<id>.genomic.fhir.json` | DiagnosticReport; Observations for resistance genes and mutations, susceptibility panel, MLST, virulence score, capsule, O antigen, cgMLST, plasmids and sequencing QC; Device; Provenance. **No patient data**: the subject is the reference `Patient/<id>-patient`. |
| clinical (with `--patient_metadata`) | `fhir/clinical/` | Patient, Specimen, Encounter and ServiceRequest per sample; Organization, Practitioner and PractitionerRole once. **Personal data.** |
| link (with `--patient_metadata`) | `fhir/bundle/<id>.bundle.fhir.json` | One FHIR `transaction` per sample, with every reference resolved inside the bundle. **Personal data.** |

```bash
nextflow run . -profile docker --input samplesheet.csv \
  --patient_metadata site/patients.csv \
  --organization_metadata site/organization.csv \
  --practitioner_metadata site/practitioner.csv \
  --performer_org_id 100000001
```

The CSV columns are described in [docs/clinical_metadata.md](docs/clinical_metadata.md). Keep
these files, and the `fhir/clinical` and `fhir/bundle` outputs, out of version control.

A sample with no row in the patient table gets a genomic bundle only:
- It is listed as `missing_clinical` in `fhir/bundle/link_summary.tsv`.
- `--require_clinical` turns that into an error.

### Upload

Upload runs only when `--fhir_server_url` is given. It sends only linked bundles that passed
validation. Credentials are Nextflow secrets, never parameters or files in the repository:

```bash
nextflow secrets set KPFHIR_CLIENT_ID     '<client id>'
nextflow secrets set KPFHIR_CLIENT_SECRET '<client secret>'
nextflow run . -profile docker --input samplesheet.csv --patient_metadata site/patients.csv \
  --fhir_profile satusehat \
  --fhir_server_url https://<server>/fhir --fhir_auth_url https://<sso>/realms/<realm>
```

## Output structure

```
results/
├── pipeline_info/      execution report, timeline, trace, DAG, software_versions.yml
├── assembly/           <id>_contigs.fasta (Illumina), <id>_assembly.fasta (ONT, fasta input)
├── qc/                 fastqc/  fastp/  nanoplot/  assembly/ (<id>_assembly_qc.json)  multiqc/
├── typing/             <id>_kleborate_full.txt, <id>_typing.json, <id>_lineage.json
├── plasmid/            <id>/ (MOB-suite reports, amr_hits.paf), <id>_plasmid.json, plasmid_sharing.tsv
├── cgmlst/             results_alleles.tsv, cgmlst_statistics.txt
├── reports/            <id>.summary_report.txt
└── fhir/
    ├── genomic/        <id>.genomic.fhir.json                      (PHI-free)
    ├── clinical/       clinical resources, clinical_summary.tsv   (personal data)
    ├── bundle/         <id>.bundle.fhir.json, link_summary.tsv    (personal data)
    ├── validation/     validation_summary.tsv, validation_<n>.json (validator output per batch)
    └── upload/         <id>.bundle.upload.json
```

## Support

[GitHub Issues](https://github.com/oucru-id/kp-to-fhir-full/issues)
