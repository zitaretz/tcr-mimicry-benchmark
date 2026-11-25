from tcrmimicry.geo import parse_geo_soft, parse_soft_record

SOFT = """^SERIES = GSE1
!Series_title = Toy Lynch series
!Series_summary = A first sentence.
!Series_summary = A second sentence.
!Series_overall_design = One sample.
!Series_sample_id = GSM1
!Series_supplementary_file = ftp://ftp.ncbi.nlm.nih.gov/geo/series/GSEnnn/GSE1/suppl/GSE1_RAW.tar
^SAMPLE = GSM1
!Sample_title = PBMC scTCR sample
!Sample_geo_accession = GSM1
!Sample_platform_id = GPL1
!Sample_source_name_ch1 = PBMC
!Sample_organism_ch1 = Homo sapiens
!Sample_molecule_ch1 = total RNA
!Sample_characteristics_ch1 = donor: LS-001
!Sample_characteristics_ch1 = group: previvor
!Sample_supplementary_file = NONE
!Sample_supplementary_file_1 = ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSMnnn/GSM1/suppl/GSM1_contigs.csv.gz
!Sample_relation = SRA: SRX1
"""


def test_parse_soft_record_extracts_series_sample_files_and_relations() -> None:
    inventory = parse_soft_record(SOFT)

    assert inventory.series.loc[0, "series_accession"] == "GSE1"
    assert inventory.series.loc[0, "sample_count"] == 1

    assert inventory.samples.loc[0, "sample_accession"] == "GSM1"
    assert inventory.samples.loc[0, "modality"] == "scTCR"
    assert inventory.samples.loc[0, "supplementary_file_count"] == 1
    assert inventory.samples.loc[0, "relation_count"] == 1

    assert inventory.supplementary_files["record_type"].tolist() == ["sample", "series"]
    assert inventory.supplementary_files["filename"].tolist() == [
        "GSM1_contigs.csv.gz",
        "GSE1_RAW.tar",
    ]
    assert inventory.relations.loc[0, "relation_type"] == "SRA"
    assert inventory.relations.loc[0, "relation_value"] == "SRX1"


def test_parse_geo_soft_concatenates_records() -> None:
    inventory = parse_geo_soft({"GSE1": SOFT, "GSE2": SOFT.replace("GSE1", "GSE2")})

    assert inventory.series["series_accession"].tolist() == ["GSE1", "GSE2"]
    assert inventory.samples["sample_accession"].tolist() == ["GSM1", "GSM1"]


def test_series_modality_label_takes_precedence() -> None:
    soft = SOFT.replace(
        "Toy Lynch series",
        "Characterization of TCR repertoires (scRNAseq)",
    )

    inventory = parse_soft_record(soft)

    assert inventory.samples.loc[0, "modality"] == "scRNA"
