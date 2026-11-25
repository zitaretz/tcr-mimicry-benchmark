import pandas as pd

from tcrmimicry.viral import VIRAL_TCR_COLUMNS, normalize_vdjdb


def test_normalize_vdjdb_keeps_human_mhc_i_viral_beta_rows() -> None:
    viral = normalize_vdjdb(_toy_vdjdb())

    assert list(viral.columns) == list(VIRAL_TCR_COLUMNS)
    assert viral["antigen_species"].tolist() == ["CMV", "EBV", "InfluenzaA"]
    assert viral["cdr3b"].tolist() == [
        "CASSIRSSYEQYF",
        "CASSLGQETQYF",
        "CASSIMPRECISE",
    ]


def test_normalize_vdjdb_pairs_alpha_chains_by_explicit_complex_id() -> None:
    viral = normalize_vdjdb(_toy_vdjdb())

    paired = viral.loc[viral["antigen_species"].eq("CMV")].iloc[0]
    beta_only = viral.loc[viral["antigen_species"].eq("EBV")].iloc[0]

    assert paired["cdr3a"] == "CAASSSNTGKLIF"
    assert paired["trav"] == "TRAV12-2"
    assert paired["traj"] == "TRAJ42"
    assert beta_only["cdr3a"] == ""


def test_normalize_vdjdb_cleans_genes_and_preserves_imprecise_raw_hla() -> None:
    viral = normalize_vdjdb(_toy_vdjdb())

    paired = viral.loc[viral["antigen_species"].eq("CMV")].iloc[0]
    imprecise = viral.loc[viral["antigen_species"].eq("InfluenzaA")].iloc[0]

    assert paired["trbv"] == "TRBV7-2"
    assert paired["hla"] == "HLA-A*02:01"
    assert imprecise["hla"] == ""
    assert imprecise["mhc_a"] == "HLA-A*02"


def _toy_vdjdb() -> pd.DataFrame:
    rows = [
        _row(
            complex_id=1,
            gene="TRA",
            cdr3=" caasssntgklif ",
            v_segm="TRAV12-2*01",
            j_segm="TRAJ42*01",
            antigen_epitope="NLVPMVATV",
            antigen_gene="pp65",
            antigen_species="CMV",
            tcr_hash="alpha",
        ),
        _row(
            complex_id=1,
            gene="TRB",
            cdr3="CASSIRSSYEQYF",
            v_segm="TCRBV07-02*01",
            j_segm="TRBJ2-7*01",
            antigen_epitope="NLVPMVATV",
            antigen_gene="pp65",
            antigen_species="CMV",
            tcr_hash="beta",
        ),
        _row(
            complex_id=0,
            gene="TRB",
            cdr3="CASSLGQETQYF",
            v_segm="TRBV19*01",
            j_segm="TRBJ2-5*01",
            antigen_epitope="GLCTLVAML",
            antigen_gene="BMLF1",
            antigen_species="EBV",
            tcr_hash="ebv",
        ),
        _row(
            complex_id=0,
            gene="TRB",
            cdr3="CASSMAGE",
            v_segm="TRBV7-2*01",
            j_segm="TRBJ2-7*01",
            antigen_epitope="EVDPIGHLY",
            antigen_gene="MAGEA3",
            antigen_species="HomoSapiens",
            tcr_hash="tumor",
        ),
        _row(
            complex_id=0,
            gene="TRB",
            species="MusMusculus",
            cdr3="CASSPPSGGNTLYF",
            v_segm="TRBV13-1*01",
            j_segm="TRBJ2-4*01",
            antigen_epitope="KAVYNFATM",
            antigen_gene="GP33",
            antigen_species="LCMV",
            tcr_hash="mouse",
        ),
        _row(
            complex_id=0,
            gene="TRB",
            cdr3="CASSMHCII",
            v_segm="TRBV6-5*01",
            j_segm="TRBJ2-7*01",
            mhc_a="HLA-DRA*01:01",
            mhc_b="HLA-DRB1*15:01",
            mhc_class="MHCII",
            antigen_epitope="PKYVKQNTLKLAT",
            antigen_gene="EBNA1",
            antigen_species="EBV",
            tcr_hash="mhcii",
        ),
        _row(
            complex_id=0,
            gene="TRB",
            cdr3="CASSIMPRECISE",
            v_segm="TRBV6-5*01",
            j_segm="TRBJ2-7*01",
            mhc_a="HLA-A*02",
            antigen_epitope="GILGFVFTL",
            antigen_gene="M1",
            antigen_species="InfluenzaA",
            tcr_hash="imprecise_hla",
        ),
    ]
    return pd.DataFrame(rows)


def _row(
    *,
    complex_id: int,
    gene: str,
    cdr3: str,
    v_segm: str,
    j_segm: str,
    antigen_epitope: str,
    antigen_gene: str,
    antigen_species: str,
    tcr_hash: str,
    species: str = "HomoSapiens",
    mhc_a: str = "HLA-A*02:01",
    mhc_b: str = "B2M",
    mhc_class: str = "MHCI",
) -> dict[str, object]:
    return {
        "complex.id": complex_id,
        "gene": gene,
        "cdr3": cdr3,
        "v.segm": v_segm,
        "j.segm": j_segm,
        "species": species,
        "mhc.a": mhc_a,
        "mhc.b": mhc_b,
        "mhc.class": mhc_class,
        "antigen.epitope": antigen_epitope,
        "antigen.gene": antigen_gene,
        "antigen.species": antigen_species,
        "reference.id": "PMID:1",
        "vdjdb.score": 3,
        "TCR_hash": tcr_hash,
        "method": "",
        "meta": "",
        "cdr3fix": "",
        "web.method": "",
        "web.method.seq": "",
        "web.cdr3fix.nc": "",
        "web.cdr3fix.unmp": "",
    }
