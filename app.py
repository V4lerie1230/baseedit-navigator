"""
BaseEdit-Navigator: Programmable CRISPR Guide Designer
======================================================

THESIS THIS APP DEMONSTRATES
----------------------------
A gene-editing therapy has three parts: (1) the editor protein, (2) the delivery
vehicle, (3) the guide RNA. In a bespoke, one-off therapy all three are rebuilt
from scratch, which is why Baby KJ Muldoon's treatment took ~6 months and why
Casgevy costs ~$2.2M. The programmable-platform argument is that parts (1) and
(2) -- an adenine base editor plus lipid nanoparticles -- can stay CONSTANT,
and only part (3), a 20-nucleotide guide RNA, has to change per patient.
Part (3) is just string processing over the patient's DNA. This app does that
string processing in front of you, in under a second.

HONESTY NOTE (read before demoing)
----------------------------------
Everything labelled REAL DATA is fetched live or hardcoded verbatim from a
public database (Ensembl, AlphaFold/UniProt) and was verified when this app was
written. Everything labelled MODEL ESTIMATE comes from the simplified
editing-window model in ABE_WINDOW_WEIGHTS below. Those percentages are an
illustration of how a guide scoring function behaves -- they are NOT measured
editing efficiencies from a lab, and should never be quoted as such.
"""

import re

import pandas as pd
import plotly.graph_objects as go
import requests
import streamlit as st
import streamlit.components.v1 as components

# =============================================================================
# PAGE CONFIG  (must be the first Streamlit call)
# =============================================================================
st.set_page_config(
    page_title="BaseEdit-Navigator",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="collapsed",
)

# =============================================================================
# CONSTANTS -- REAL DATA
# =============================================================================

# Ensembl canonical CPS1 transcript (carbamoyl phosphate synthetase 1, human).
CPS1_TRANSCRIPT = "ENST00000233072"
CPS1_UNIPROT = "P31327"

# Baby KJ Muldoon's variant, as described in the article:
#   CPS1 c.1003C>T  ->  codon 335 CAG (Gln) becomes TAG (premature stop)  -> p.Q335X
MUT_CDS_POS = 1003          # 1-based position in the CDS
MUT_CODON = 335             # 1-based codon number
WT_BASE, MUT_BASE = "C", "T"

# --- Offline fallback so a slow Ensembl call can never break a live demo. ---
# REAL DATA: CPS1 CDS nucleotides 801-1200 of ENST00000233072, copied verbatim
# from the Ensembl REST API. Codon 335 (nt 1003-1005 = "CAG") sits in the middle,
# so every scan in Tab 1 works identically whether we are online or not.
CPS1_FALLBACK_START = 801   # 1-based CDS coordinate of the first base below
CPS1_FALLBACK_SLICE = (
    "CCCAGCTCTTGCAGAACCACTAATTCAGAATGTCAGAAAGATTTTGGAGAGTGATCGCAA"
    "GGAGCCATTGTTTGGAATCAGTACAGGAAACTTAATAACAGGATTGGCTGCTGGTGCCAA"
    "AACCTACAAGATGTCCATGGCCAACAGAGGGCAGAATCAGCCTGTTTTGAATATCACAAA"
    "CAAACAGGCTTTCATTACTGCTCAGAATCATGGCTATGCCTTGGACAACACCCTCCCTGC"
    "TGGCTGGAAACCACTTTTTGTGAATGTCAACGATCAAACAAATGAGGGGATTATGCATGA"
    "GAGCAAACCCTTCTTCGCTGTGCAGTTCCACCCAGAGGTCACCCCGGGGCCAATAGACAC"
    "TGAGTACCTGTTTGATTCCTTTTTCTCACTGATAAAGAAA"
)

# How wide a slice of DNA around the mutation we scan for guides.
FLANK = 45

# PAM definitions. N = any base.
#   SpCas9      -> NGG  (the standard, off-the-shelf enzyme)
#   ABE8e-NGC   -> NGC  (the PAM-relaxed editor engineered for Baby KJ,
#                        per the article; real-world PAM-variant Cas9 domains
#                        such as SpRY/Cas9-NG tolerate non-NGG PAMs)
PAMS = {
    "Standard SpCas9 (NGG PAM)": "NGG",
    "Engineered ABE8e (NGC PAM)": "NGC",
}

# The optimal adenine base editing window, in protospacer coordinates.
EDIT_WINDOW = (4, 8)

# MODEL ESTIMATE: relative A->G activity by position in the 20-nt protospacer.
# Shaped like a published ABE activity profile (peak at positions 5-7, falling
# off sharply outside 4-8), but these are illustrative weights, not lab values.
ABE_WINDOW_WEIGHTS = {
    1: 0.02, 2: 0.05, 3: 0.20, 4: 0.60, 5: 0.95, 6: 1.00,
    7: 0.85, 8: 0.45, 9: 0.15, 10: 0.06,
    **{p: 0.02 for p in range(11, 21)},
}

ACCENT_RED = "#E74C3C"      # the colour residue 335 is painted in Tab 3
ACCENT_GREEN = "#27AE60"
ACCENT_BLUE = "#2E86DE"

# =============================================================================
# THERAPY PRESETS FOR TAB 2 -- REAL DATA
# Each 40-bp context below was pulled from the Ensembl REST API at build time.
# =============================================================================
THERAPIES = {
    "CPS1 — Baby KJ (bespoke ABE8e, in vivo LNP)": {
        # REAL DATA: CPS1 CDS nt 984-1023, with position 1003 already mutated C>T
        # (i.e. this is the PATIENT's sequence, the one we have to repair).
        # Codon 335 is "TAG" at positions 20-22 below; it should read "CAG".
        "seq": "ACAGGCTTTCATTACTGCTTAGAATCATGGCTATGCCTTG",
        "target_pos": 20,   # 1-based position of nt 1003 in the string above
        "locus": "CPS1 CDS c.1003C>T (p.Q335X), chr2",
        "editor": "ABE8e, PAM-relaxed (NGC)",
        "delivery": "In vivo lipid nanoparticle to liver",
        "goal": "Restore the TAG stop codon back to CAG (Gln) — reverse a nonsense mutation.",
        "status": "First-ever bespoke in vivo base editing therapy; dosed in ~6 months.",
        "price_tag": "Bespoke, n = 1",
    },
    "PCSK9 — VERVE-102 (in vivo LNP base editing)": {
        # chr1:55,040,026-55,040,065 (GRCh38, + strand). PCSK9 exon 1 ends at
        # 55,040,044 = position 19; the canonical GT splice donor is at
        # positions 20-21. An A>G edit on the opposite strand turns that
        # GT donor into GC and silences the gene.
        "seq": "CTTCCACCGCTGCGCCAAGGTGCGGGTGTAGGGATGGGAG",
        "target_pos": 21,   # the T of the intron-1 GT splice donor
        "locus": "PCSK9 exon 1 / intron 1 splice donor, chr1:55,040,046",
        "editor": "Adenine base editor (A>G)",
        "delivery": "In vivo lipid nanoparticle to liver",
        "goal": "Break the splice donor so PCSK9 is never made — permanently lower LDL cholesterol.",
        "status": "In clinical trials (VERVE-102); one-and-done infusion.",
        "price_tag": "Aiming at a one-off infusion",
    },
    "BCL11A — Casgevy (ex vivo Cas9 nuclease)": {
        # chr2 region around the BCL11A +58 erythroid enhancer. Casgevy's
        # clinical spacer, CTAACAGTTGCTTTTATCAC, is the reverse complement of
        # positions 11-30 below, with a real AGG (NGG) PAM. REAL DATA.
        "seq": "CCTGGAGCCTGTGATAAAAGCAACTGTTAGCTTGCACTAG",
        "target_pos": 14,   # the first A of the GATA1 "GATAA" motif — comparison only
        "locus": "BCL11A +58 erythroid enhancer (GATA1 motif), chr2",
        "editor": "SpCas9 NUCLEASE — cuts DNA, does not base edit",
        "delivery": "Ex vivo: harvest stem cells, edit, myeloablative chemo, re-infuse",
        "goal": "Destroy the enhancer so fetal haemoglobin switches back on in sickle cell disease.",
        "status": "Approved — and ~$2.2M, plus a hospital stay and chemotherapy.",
        "price_tag": "~$2.2M, ex vivo",
    },
}

# =============================================================================
# CORE SEQUENCE LOGIC  (pure Python -- no network, no surprises)
# =============================================================================

COMPLEMENT = {"A": "T", "T": "A", "G": "C", "C": "G", "N": "N"}


def revcomp(seq: str) -> str:
    """Reverse complement of a DNA string."""
    return "".join(COMPLEMENT.get(b, "N") for b in reversed(seq.upper()))


def gc_content(seq: str) -> float:
    """GC content as a percentage. Guides in the ~30-80% band behave best."""
    if not seq:
        return 0.0
    return 100.0 * sum(b in "GC" for b in seq.upper()) / len(seq)


def pam_matches(pam: str, pattern: str) -> bool:
    """True if a 3-nt PAM matches a pattern like 'NGG' (N = any base)."""
    if len(pam) != len(pattern):
        return False
    return all(p == "N" or p == b for b, p in zip(pam.upper(), pattern))


def scan_protospacers(strand_seq: str, target_idx: int, pam_pattern: str):
    """
    Find every 20-nt spacer on ONE strand that puts a specific adenine inside
    the protospacer, with a PAM matching `pam_pattern` immediately downstream.

    `strand_seq`   the strand the editor would bind (the protospacer strand)
    `target_idx`   0-based index into strand_seq of the adenine we want to edit
    returns        a list of dicts, best (lowest bystander risk) first

    Layout of a candidate, 5'->3' along strand_seq:
        [ spacer: 20 nt ][ PAM: 3 nt ]
    Protospacer position 1 is the 5'-most base of the spacer, i.e. the base
    furthest from the PAM. That is the coordinate system the editing window
    (positions 4-8) is defined in.
    """
    seq = strand_seq.upper()
    results = []

    for start in range(0, len(seq) - 23 + 1):
        spacer = seq[start:start + 20]
        pam = seq[start + 20:start + 23]

        if "N" in spacer or not pam_matches(pam, pam_pattern):
            continue

        # Where does our target adenine land inside this spacer? (1-based)
        position = target_idx - start + 1
        if not (1 <= position <= 20):
            continue
        if spacer[position - 1] != "A":
            continue  # an adenine base editor can only act on an A

        # Every OTHER adenine in the spacer is a potential bystander edit.
        other_as = [i + 1 for i, b in enumerate(spacer) if b == "A" and i + 1 != position]
        in_window_bystanders = [p for p in other_as if EDIT_WINDOW[0] <= p <= EDIT_WINDOW[1]]

        # MODEL ESTIMATE -- see ABE_WINDOW_WEIGHTS.
        on_target_weight = ABE_WINDOW_WEIGHTS[position]
        bystander_weight = sum(ABE_WINDOW_WEIGHTS[p] for p in other_as)
        total_weight = on_target_weight + bystander_weight
        purity = 100.0 * on_target_weight / total_weight if total_weight else 0.0

        results.append({
            "spacer": spacer,
            "pam": pam,
            "position": position,
            "in_window": EDIT_WINDOW[0] <= position <= EDIT_WINDOW[1],
            "window_efficiency": round(100.0 * on_target_weight, 1),   # MODEL ESTIMATE
            "bystander_risk": round(100.0 - purity, 1),                # MODEL ESTIMATE
            "n_bystanders": len(other_as),
            "n_bystanders_in_window": len(in_window_bystanders),
            "bystander_positions": other_as,
            "gc": round(gc_content(spacer), 1),
            "offset": start,
        })

    # Rank: inside the window first, then highest on-target weight, then cleanest.
    results.sort(key=lambda g: (not g["in_window"], -g["window_efficiency"], g["bystander_risk"]))
    return results


def design_guides(sense_seq: str, target_pos_1based: int, pam_pattern: str):
    """
    Design guides to repair one base in a double-stranded context.

    An adenine base editor only ever writes A->G. So:
      * if the base to fix is an A on the sense strand, the editor binds the SENSE strand;
      * if it is a T on the sense strand (our CPS1 and PCSK9 cases), then the
        complementary base on the ANTISENSE strand is an A -- so the guide is
        designed against the antisense strand, and fixing it restores C on the sense strand.
    Returns (guides, strand_label, strand_sequence, target_index_on_that_strand).
    """
    sense = sense_seq.upper()
    idx = target_pos_1based - 1
    base = sense[idx]

    if base == "A":
        return scan_protospacers(sense, idx, pam_pattern), "sense (+)", sense, idx

    if base == "T":
        anti = revcomp(sense)
        anti_idx = len(sense) - 1 - idx          # same physical base, other strand
        return scan_protospacers(anti, anti_idx, pam_pattern), "antisense (−)", anti, anti_idx

    # G or C: an adenine base editor cannot touch it.
    return [], "n/a", sense, idx


def translate(seq: str) -> str:
    """Minimal DNA -> protein translation, for showing the stop codon being fixed."""
    table = {
        "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L",
        "CTA": "L", "CTG": "L", "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
        "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "TCT": "S", "TCC": "S",
        "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
        "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A",
        "GCA": "A", "GCG": "A", "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
        "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "AAT": "N", "AAC": "N",
        "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
        "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R",
        "CGA": "R", "CGG": "R", "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
        "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
    }
    return "".join(table.get(seq[i:i + 3].upper(), "X") for i in range(0, len(seq) - 2, 3))


# =============================================================================
# DATA FETCHING  (cached, and every single call has a fallback)
# =============================================================================

@st.cache_data(show_spinner=False, ttl=3600)
def fetch_cps1_cds():
    """
    Pull the real human CPS1 coding sequence from the Ensembl REST API.

    Returns (sequence, offset, source_label) where `offset` is the 1-based CDS
    coordinate of sequence[0]. On ANY failure -- timeout, rate limit, no
    network, Ensembl returning something unexpected -- we fall back to the
    hardcoded verbatim slice above, so the demo cannot break on stage.
    """
    url = f"https://rest.ensembl.org/sequence/id/{CPS1_TRANSCRIPT}"
    try:
        r = requests.get(
            url,
            params={"type": "cds"},
            headers={"Content-Type": "application/json"},
            timeout=6,
        )
        r.raise_for_status()
        seq = r.json()["seq"].upper()

        # Sanity-check that Ensembl gave us what we think it did before trusting it.
        if len(seq) > MUT_CDS_POS + 10 and seq[MUT_CDS_POS - 1:MUT_CDS_POS + 2] == "CAG":
            return seq, 1, "Ensembl REST API (live)"
    except Exception:
        pass

    return CPS1_FALLBACK_SLICE, CPS1_FALLBACK_START, "offline fallback slice (verified copy)"


@st.cache_data(show_spinner=False, ttl=3600)
def fetch_alphafold_pdb(uniprot_id: str = CPS1_UNIPROT):
    """
    Fetch the AlphaFold predicted structure for a UniProt accession.
    Returns (pdb_text, source_label, model_url). pdb_text is None if the
    server-side fetch fails -- Tab 3 then falls back to loading the structure
    directly in the visitor's browser instead of giving up.
    """
    try:
        meta = requests.get(
            f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot_id}", timeout=8
        )
        meta.raise_for_status()
        entry = meta.json()[0]
        pdb_url = entry["pdbUrl"]

        pdb = requests.get(pdb_url, timeout=20)
        pdb.raise_for_status()
        return pdb.text, f"AlphaFold DB v{entry.get('latestVersion', '?')} (live)", pdb_url
    except Exception:
        # Known-good direct file path, used if only the metadata endpoint is down.
        return None, "AlphaFold DB (loaded in your browser)", (
            f"https://alphafold.ebi.ac.uk/files/AF-{uniprot_id}-F1-model_v6.pdb"
        )


# =============================================================================
# SMALL UI HELPERS
# =============================================================================

st.markdown(
    """
    <style>
      .block-container {padding-top: 2.2rem; max-width: 1400px;}
      .seqbox {font-family: 'SFMono-Regular', Consolas, monospace; font-size: 15px;
               letter-spacing: 1px; line-height: 2.1; word-break: break-all;
               background: #0e1117; border: 1px solid #262730; border-radius: 8px;
               padding: 14px 16px;}
      .b    {padding: 2px 1px; border-radius: 3px;}
      .hit  {background: #E74C3C; color: #fff; font-weight: 700;}
      .win  {background: #27AE60; color: #fff; font-weight: 700;}
      .bys  {background: #F39C12; color: #1a1a1a; font-weight: 700;}
      .pam  {background: #2E86DE; color: #fff; font-weight: 700;}
      .spc  {background: #2b3a4a; color: #dfe6ec;}
      .thesis {background: linear-gradient(90deg, #11998e22, #38ef7d11);
               border-left: 4px solid #27AE60; border-radius: 6px;
               padding: 14px 18px; margin: 4px 0 18px 0;}
      .tag {display:inline-block; font-size:11px; letter-spacing:.6px;
            text-transform:uppercase; padding:2px 8px; border-radius:10px;
            background:#262730; color:#9aa6b2; margin-right:6px;}
    </style>
    """,
    unsafe_allow_html=True,
)


def seq_html(seq: str, classes: dict, title: str = "") -> str:
    """Render a DNA string with per-base CSS classes. `classes` maps 0-based index -> class."""
    body = "".join(
        f'<span class="b {classes.get(i, "")}">{b}</span>' for i, b in enumerate(seq)
    )
    head = f'<div style="color:#9aa6b2;font-size:12px;margin-bottom:6px">{title}</div>' if title else ""
    return f'<div class="seqbox">{head}{body}</div>'


def guide_badges(g: dict) -> str:
    """One-line verdict chips for a candidate guide."""
    if g["in_window"]:
        verdict = f'<span style="color:{ACCENT_GREEN};font-weight:700">✓ inside the editing window</span>'
    else:
        verdict = f'<span style="color:{ACCENT_RED};font-weight:700">✗ outside the editing window</span>'
    return (
        f'{verdict} &nbsp;·&nbsp; target A at protospacer position '
        f'<b>{g["position"]}</b> &nbsp;·&nbsp; GC <b>{g["gc"]}%</b> '
        f'&nbsp;·&nbsp; <b>{g["n_bystanders_in_window"]}</b> bystander A(s) in window 4–8'
    )


# =============================================================================
# HEADER + THESIS BANNER + KPI CARDS
# =============================================================================
left, right = st.columns([0.72, 0.28])
with left:
    st.title("🧬 BaseEdit-Navigator")
    st.markdown(
        "#### Programmable CRISPR Guide Designer &nbsp;·&nbsp; "
        "<span style='color:#9aa6b2;font-weight:400'>by Valerie Arismendy</span>",
        unsafe_allow_html=True,
    )
with right:
    st.markdown(
        '<div style="text-align:right;padding-top:28px;color:#9aa6b2;font-size:13px">'
        "TKS Virtual Innovate<br/><b>Focus Build — Global Demo Day 2026</b></div>",
        unsafe_allow_html=True,
    )

st.markdown(
    '<div class="thesis">'
    '<span class="tag">companion to my focus article</span>'
    '<b>“Rewriting the Code of Life: How CRISPR Gene Therapies Are Moving From Lab to Patient”</b>'
    "<br/><br/>"
    "My argument: the future of CRISPR is <b>not</b> a parade of one-off $2M drugs. "
    "It is a <b>programmable platform</b> — the adenine base editor and the lipid nanoparticle "
    "that delivers it stay <i>constant</i>, and the only patient-specific part is a "
    "20-nucleotide guide RNA that software designs in seconds. "
    "This app is that software, running on the real mutation that nearly killed Baby KJ Muldoon."
    "</div>",
    unsafe_allow_html=True,
)

# Plain metrics with captions underneath -- a coloured delta arrow next to
# "~6 Months" would read as if six months were an improvement.
k1, k2, k3, k4 = st.columns(4)
for col, label, value, note in [
    (k1, "Bespoke therapy, lab → patient", "~6 Months", "Baby KJ Muldoon, CPS1 — the record"),
    (k2, "Ex vivo approved therapy", "$2.2M", "Casgevy, plus chemotherapy"),
    (k3, "Platform gRNA design", "< 5 Seconds", "this app, on the same mutation"),
    (k4, "Patient-specific payload", "20 nt", "editor + LNP stay unchanged"),
]:
    col.metric(label, value)
    col.caption(note)

st.divider()

tab1, tab2, tab3 = st.tabs([
    "  1 · Live Patient Simulation: Baby KJ (CPS1 Q335X)  ",
    "  2 · Custom Mutation & Platform Benchmark  ",
    "  3 · 3D Structural Viewer (CPS1 Q335 hotspot)  ",
])

# =============================================================================
# TAB 1 -- BABY KJ
# =============================================================================
with tab1:
    cds, offset, source = fetch_cps1_cds()

    st.caption(
        f"**Sequence source:** {source} &nbsp;·&nbsp; transcript `{CPS1_TRANSCRIPT}` "
        f"&nbsp;·&nbsp; {len(cds):,} nt loaded starting at CDS position {offset}"
    )

    # --- Locate the mutation inside whatever slice we loaded. ---------------
    mut_idx_in_seq = MUT_CDS_POS - offset          # 0-based index of CDS nt 1003
    codon_start = mut_idx_in_seq                   # nt 1003 is the 1st base of codon 335
    wt_codon = cds[codon_start:codon_start + 3]

    # Build the patient's (mutant) sequence: a single C -> T substitution.
    patient_cds = cds[:mut_idx_in_seq] + MUT_BASE + cds[mut_idx_in_seq + 1:]
    mut_codon = patient_cds[codon_start:codon_start + 3]

    c1, c2 = st.columns([0.5, 0.5])
    with c1:
        st.markdown("##### The variant")
        st.markdown(
            f"""
| | |
|---|---|
| Gene | **CPS1** (carbamoyl phosphate synthetase 1) |
| Variant | **c.{MUT_CDS_POS}{WT_BASE}>{MUT_BASE}** |
| Codon | **{MUT_CODON}** (CDS nt {MUT_CDS_POS}–{MUT_CDS_POS + 2}) |
| Protein | `{wt_codon}` → `{mut_codon}` &nbsp;·&nbsp; **{translate(wt_codon)} → {translate(mut_codon) if translate(mut_codon) != '*' else 'STOP'}** |
| Consequence | **p.Q{MUT_CODON}X** — premature stop, no functional enzyme, ammonia builds up |
| Repair needed | sense strand **T → C**, i.e. antisense strand **A → G** |
            """
        )
    with c2:
        st.markdown("##### Why an *adenine* base editor")
        st.info(
            "An adenine base editor only writes **A → G**. The base we must fix is a "
            "**T** on the sense strand — so the editor works on the **antisense strand**, "
            "where that same position is an **A**. Turning that A into a G restores the "
            "**C** on the sense strand, and `TAG` becomes `CAG` (glutamine) again. "
            "No double-strand break, no cutting, no donor DNA template.",
            icon="🧪",
        )

    # --- Show the actual sequence, mutation highlighted. -------------------
    win_lo = max(0, mut_idx_in_seq - FLANK)
    win_hi = min(len(patient_cds), mut_idx_in_seq + FLANK + 1)
    sense_window = patient_cds[win_lo:win_hi]
    target_in_window = mut_idx_in_seq - win_lo     # 0-based, within sense_window

    st.markdown("##### Patient sense strand, 5′ → 3′")
    st.markdown(
        seq_html(
            sense_window,
            {target_in_window: "hit"},
            f"CDS nt {win_lo + offset}–{win_hi + offset - 1} &nbsp;·&nbsp; "
            f"<span style='color:#E74C3C'>red</span> = the mutated base at nt {MUT_CDS_POS} "
            f"(should be {WT_BASE}, patient has {MUT_BASE})",
        ),
        unsafe_allow_html=True,
    )

    st.divider()
    st.markdown("### Off-the-shelf enzyme vs. engineered enzyme")
    st.markdown(
        "Both columns scan the **same patient DNA** for the **same repair**. The only thing "
        "that changes is which PAM the enzyme will accept — and that one constraint decides "
        "whether a usable guide exists at all."
    )

    scan_cols = st.columns(2)
    scan_results = {}

    for col, (label, pam) in zip(scan_cols, PAMS.items()):
        guides, strand, strand_seq, strand_target_idx = design_guides(
            sense_window, target_in_window + 1, pam
        )
        scan_results[label] = guides
        in_window = [g for g in guides if g["in_window"]]

        with col:
            st.markdown(f"#### {label}")
            st.caption(
                f"Scanned the **{strand}** strand · `{pam}` PAM · "
                f"{len(guides)} guide(s) place the target A anywhere in the protospacer, "
                f"**{len(in_window)}** of them inside the optimal window "
                f"{EDIT_WINDOW[0]}–{EDIT_WINDOW[1]}."
            )

            if not guides:
                st.error(
                    f"**No guide RNA exists.** There is no `{pam}` PAM positioned anywhere "
                    "that would put the target adenine into a protospacer. "
                    "With this enzyme, Baby KJ is untreatable.",
                    icon="🚫",
                )
                continue

            if not in_window:
                st.error(
                    f"**Guides exist, but all of them miss.** The closest one puts the target "
                    f"adenine at protospacer position **{guides[0]['position']}**, outside the "
                    f"{EDIT_WINDOW[0]}–{EDIT_WINDOW[1]} editing window where this editor is "
                    "actually active. Editing would be inefficient at best.",
                    icon="⚠️",
                )
            else:
                st.success(
                    f"**Usable guide found.** The target adenine lands at protospacer "
                    f"position **{in_window[0]['position']}** — right inside the "
                    f"{EDIT_WINDOW[0]}–{EDIT_WINDOW[1]} window.",
                    icon="✅",
                )

            best = guides[0]

            # Paint the winning candidate: spacer, target A, bystanders, PAM.
            classes = {}
            for i in range(20):
                classes[best["offset"] + i] = "spc"
            for p in best["bystander_positions"]:
                classes[best["offset"] + p - 1] = "bys"
            classes[best["offset"] + best["position"] - 1] = "win" if best["in_window"] else "hit"
            for i in range(20, 23):
                classes[best["offset"] + i] = "pam"

            st.markdown(
                seq_html(
                    strand_seq,
                    classes,
                    f"{strand} strand &nbsp;·&nbsp; "
                    "<span style='color:#2E86DE'>blue</span> = PAM, "
                    "<span style='color:#27AE60'>green</span>/"
                    "<span style='color:#E74C3C'>red</span> = target A, "
                    "<span style='color:#F39C12'>orange</span> = bystander A",
                ),
                unsafe_allow_html=True,
            )

            st.markdown(f"**Top candidate** — {guide_badges(best)}", unsafe_allow_html=True)
            st.code(f"spacer 5'-{best['spacer']}-3'   PAM: {best['pam']}", language="text")

            m1, m2, m3 = st.columns(3)
            m1.metric("Protospacer position", best["position"])
            m2.metric("Window efficiency*", f"{best['window_efficiency']}%")
            m3.metric("Bystander risk*", f"{best['bystander_risk']}%")

            if len(guides) > 1:
                with st.expander(f"All {len(guides)} candidate guides for this enzyme"):
                    st.dataframe(
                        pd.DataFrame([{
                            "Spacer (5'→3')": g["spacer"],
                            "PAM": g["pam"],
                            "Target A pos": g["position"],
                            "In window 4–8": "✓" if g["in_window"] else "✗",
                            "Bystander A's": g["n_bystanders"],
                            "…in window": g["n_bystanders_in_window"],
                            "GC %": g["gc"],
                            "Window eff.* %": g["window_efficiency"],
                            "Bystander risk* %": g["bystander_risk"],
                        } for g in guides]),
                        use_container_width=True,
                        hide_index=True,
                    )

    st.caption(
        "\\* **Window efficiency** and **bystander risk** are MODEL ESTIMATES from the "
        "simplified editing-window profile in `ABE_WINDOW_WEIGHTS` — they show how a guide "
        "scoring function ranks candidates. They are not measured laboratory efficiencies."
    )

    # --- The punchline, stated from the computed numbers, not hardcoded. ---
    ngg = [g for g in scan_results["Standard SpCas9 (NGG PAM)"] if g["in_window"]]
    ngc = [g for g in scan_results["Engineered ABE8e (NGC PAM)"] if g["in_window"]]
    st.divider()
    if ngc and not ngg:
        st.markdown(
            f'<div class="thesis"><b>This is the whole argument, in one line.</b><br/><br/>'
            f"The standard NGG enzyme yields <b>{len(ngg)}</b> usable guides for Baby KJ's "
            f"mutation. Relaxing the PAM to NGC yields <b>{len(ngc)}</b>. The DNA never changed; "
            "the <i>software constraint</i> did. That is why KJ's team had to engineer an "
            "ABE8e that reads a non-standard PAM — and why, once you have an editor with a "
            "relaxed PAM plus a constant LNP, the next patient needs nothing but a new "
            "20-mer from a scan like this one.</div>",
            unsafe_allow_html=True,
        )
    else:
        st.markdown(
            f'<div class="thesis"><b>Scan result:</b> NGG gives {len(ngg)} in-window guide(s), '
            f"NGC gives {len(ngc)}. Compare the protospacer positions above — the PAM constraint, "
            "not the patient's DNA, is what decides whether a clean guide exists.</div>",
            unsafe_allow_html=True,
        )

# =============================================================================
# TAB 2 -- CUSTOM MUTATION + BENCHMARK
# =============================================================================
with tab2:
    st.markdown("### Design a guide for any mutation")
    st.markdown(
        "This is the platform claim made literal: the editor and the delivery vehicle are "
        "fixed, so point the same scanner at a different piece of DNA and it returns a new "
        "guide immediately. Pick a therapy from my article, or paste your own sequence."
    )

    mode = st.radio(
        "Input",
        ["Pick a therapy from my article", "Paste my own 40-bp sequence"],
        horizontal=True,
        label_visibility="collapsed",
    )

    if mode == "Pick a therapy from my article":
        choice = st.selectbox("Therapy", list(THERAPIES.keys()))
        t = THERAPIES[choice]
        seq_in, pos_in = t["seq"], t["target_pos"]

        i1, i2, i3 = st.columns(3)
        i1.markdown(f"**Locus**  \n{t['locus']}")
        i2.markdown(f"**Editor**  \n{t['editor']}")
        i3.markdown(f"**Delivery**  \n{t['delivery']}")
        st.markdown(f"**Goal of the edit:** {t['goal']}")
        st.caption(f"Status: {t['status']} · {t['price_tag']}")

        if "BCL11A" in choice:
            st.warning(
                "**Important caveat for your demo:** Casgevy uses a Cas9 **nuclease** that "
                "cuts DNA, not a base editor. The spacer below is Casgevy's real clinical "
                "guide with its real NGG PAM, but the base-editing window metrics are shown "
                "for comparison only — don't claim Casgevy is a base-editing therapy.\n\n"
                "What the scan *does* show honestly: the GATA1 motif is an A-rich run "
                "(`GATAAAAG`), so any adenine base editor pointed at it carries a high "
                "bystander risk. That is a real argument for why this locus is disrupted "
                "with a cut rather than rewritten base by base.",
                icon="⚠️",
            )
    else:
        raw = st.text_input(
            "Paste 40 bp of DNA (sense strand, A/C/G/T only)",
            value=THERAPIES["CPS1 — Baby KJ (bespoke ABE8e, in vivo LNP)"]["seq"],
        )
        # Silently drop spaces, digits, newlines and stray characters so a paste
        # from any genome browser just works.
        seq_in = re.sub(r"[^ACGTN]", "", raw.upper())
        pos_in = 0
        if len(seq_in) < 23:
            # NOTE: deliberately NOT st.stop() -- that halts the whole script run
            # and would blank out Tab 3 in the middle of a live demo.
            st.warning(
                "Paste at least 23 bases — a guide needs a 20-nt spacer plus a 3-nt PAM. "
                f"Currently {len(seq_in)} valid base(s).",
                icon="✏️",
            )
            seq_in = ""
        else:
            pos_in = st.slider(
                "Position of the base to correct (1-based). An adenine base editor can fix "
                "a **T → C** on this strand, or an **A → G** directly.",
                1, len(seq_in), min(24, len(seq_in)),
            )

    base_at = "?"
    pam = "NGC"
    if seq_in:
        pam_choice = st.selectbox("Editor PAM", list(PAMS.keys()), index=1)
        pam = PAMS[pam_choice]
        base_at = seq_in[pos_in - 1]
        st.markdown(
            seq_html(
                seq_in,
                {pos_in - 1: "hit"},
                f"sense strand &nbsp;·&nbsp; position {pos_in} = <b>{base_at}</b>",
            ),
            unsafe_allow_html=True,
        )

    if base_at == "?":
        pass          # nothing valid to scan yet; the benchmark below still renders
    elif base_at not in ("A", "T"):
        st.error(
            f"Position {pos_in} is a **{base_at}**. An adenine base editor writes A→G only, "
            "so it cannot repair a G or a C at this position. Pick an A or a T — that is a "
            "real limitation of base editing, not a bug in this app.",
            icon="🚫",
        )
    else:
        guides, strand, strand_seq, _ = design_guides(seq_in, pos_in, pam)
        in_window = [g for g in guides if g["in_window"]]
        st.caption(
            f"Editor binds the **{strand}** strand · `{pam}` PAM · {len(guides)} candidate(s), "
            f"{len(in_window)} inside the {EDIT_WINDOW[0]}–{EDIT_WINDOW[1]} window."
        )

        if not guides:
            st.error(
                f"No `{pam}` PAM is positioned to put that base in a protospacer. Try the "
                "relaxed-PAM editor, or a longer sequence context.",
                icon="🚫",
            )
        else:
            best = guides[0]
            st.markdown(f"**Best guide** — {guide_badges(best)}", unsafe_allow_html=True)
            st.code(f"spacer 5'-{best['spacer']}-3'   PAM: {best['pam']}", language="text")
            g1, g2, g3, g4 = st.columns(4)
            g1.metric("Target A position", best["position"])
            g2.metric("Window efficiency*", f"{best['window_efficiency']}%")
            g3.metric("Bystander risk*", f"{best['bystander_risk']}%")
            g4.metric("GC content", f"{best['gc']}%")

            st.dataframe(
                pd.DataFrame([{
                    "Spacer (5'→3')": g["spacer"],
                    "PAM": g["pam"],
                    "Target A pos": g["position"],
                    "In window": "✓" if g["in_window"] else "✗",
                    "Bystanders": g["n_bystanders"],
                    "…in window": g["n_bystanders_in_window"],
                    "GC %": g["gc"],
                    "Window eff.* %": g["window_efficiency"],
                    "Bystander risk* %": g["bystander_risk"],
                } for g in guides]),
                use_container_width=True,
                hide_index=True,
            )

    # ----------------------------------------------------------------------
    # Platform benchmark chart -- all three therapies, same scanner.
    # ----------------------------------------------------------------------
    st.divider()
    st.markdown("### Platform benchmark: three therapies, one scanner")

    rows = []
    for name, t in THERAPIES.items():
        gs, _, _, _ = design_guides(t["seq"], t["target_pos"], "NGC")
        gs_ngg, _, _, _ = design_guides(t["seq"], t["target_pos"], "NGG")
        pool = [g for g in gs + gs_ngg if g["in_window"]] or (gs + gs_ngg)
        pool.sort(key=lambda g: (not g["in_window"], -g["window_efficiency"], g["bystander_risk"]))
        short = name.split("—")[0].strip()
        if pool:
            b = pool[0]
            rows.append({
                "Therapy": short,
                "Optimal Window Efficiency (%)": b["window_efficiency"],
                "Bystander Edit Risk (%)": b["bystander_risk"],
                "Spacer": b["spacer"],
                "PAM": b["pam"],
                "Target A pos": b["position"],
            })
        else:
            rows.append({
                "Therapy": short,
                "Optimal Window Efficiency (%)": 0.0,
                "Bystander Edit Risk (%)": 0.0,
                "Spacer": "none found",
                "PAM": "—",
                "Target A pos": 0,
            })

    df = pd.DataFrame(rows)

    fig = go.Figure()
    fig.add_bar(
        name="Optimal Window Efficiency (%)",
        x=df["Therapy"], y=df["Optimal Window Efficiency (%)"],
        marker_color=ACCENT_GREEN,
        text=[f"{v:.0f}%" for v in df["Optimal Window Efficiency (%)"]],
        textposition="outside",
        hovertemplate="<b>%{x}</b><br>Window efficiency: %{y:.1f}%<extra></extra>",
    )
    fig.add_bar(
        name="Bystander Edit Risk (%)",
        x=df["Therapy"], y=df["Bystander Edit Risk (%)"],
        marker_color="#F39C12",
        text=[f"{v:.0f}%" for v in df["Bystander Edit Risk (%)"]],
        textposition="outside",
        hovertemplate="<b>%{x}</b><br>Bystander risk: %{y:.1f}%<extra></extra>",
    )
    fig.update_layout(
        barmode="group",
        template="plotly_dark",
        height=430,
        yaxis_title="Model score (%)",
        yaxis_range=[0, 115],
        legend=dict(orientation="h", y=1.12, x=0),
        margin=dict(t=60, b=40, l=10, r=10),
        title=dict(
            text="Best guide per therapy — MODEL ESTIMATES, not experimental efficiencies",
            font=dict(size=14),
        ),
    )
    st.plotly_chart(fig, use_container_width=True)

    st.dataframe(df, use_container_width=True, hide_index=True)
    st.caption(
        "\\* Both series are computed by this app's scoring model from **real genomic "
        "sequence** (Ensembl). The sequences and PAMs are real; the percentages are a "
        "model of how editing-window position affects outcome, and must not be presented "
        "as measured clinical or laboratory efficiencies."
    )

# =============================================================================
# TAB 3 -- 3D STRUCTURE
# =============================================================================
with tab3:
    st.markdown("### CPS1 — AlphaFold structure, with the Q335 hotspot in red")
    st.markdown(
        "This is the 1,500-residue CPS1 enzyme Baby KJ could not make. Residue **335**, "
        "where his nonsense mutation truncated the protein, is painted in red. Everything "
        "downstream of it was simply never built."
    )

    pdb_text, af_source, model_url = fetch_alphafold_pdb()
    st.caption(
        f"**Structure source:** {af_source} &nbsp;·&nbsp; UniProt `{CPS1_UNIPROT}` "
        f"&nbsp;·&nbsp; [model file]({model_url})"
    )

    s1, s2 = st.columns([0.68, 0.32])
    with s1:
        style = st.radio(
            "Representation", ["cartoon", "surface", "sphere"],
            horizontal=True, label_visibility="collapsed",
        )
    with s2:
        spin = st.toggle("Auto-spin", value=False)

    # Build the viewer with py3Dmol. If the PDB arrived server-side we inline it;
    # if it did not, we inject a browser-side download into the very same viewer,
    # so this tab renders either way.
    try:
        import py3Dmol

        view = py3Dmol.view(width=1150, height=600)
        if pdb_text:
            view.addModel(pdb_text, "pdb")
        view.setBackgroundColor("#0e1117")
        view.setStyle({}, {style: {"color": "#56657a", "opacity": 0.92}})
        # Residue 335 in bright red, as spheres + sticks so it is unmistakable on stage.
        view.addStyle({"resi": 335}, {"sphere": {"color": ACCENT_RED, "radius": 2.4}})
        view.addStyle({"resi": 335}, {"stick": {"color": ACCENT_RED, "radius": 0.5}})
        view.addResLabels(
            {"resi": 335},
            {"fontColor": "white", "backgroundColor": ACCENT_RED, "fontSize": 15,
             "showBackground": True},
        )
        view.zoomTo()
        if spin:
            view.spin(True)

        html = view._make_html()

        # py3Dmol names its JS objects with a per-call unique id, e.g.
        # `viewer_17968466753075833`. Read the real names out of the generated
        # HTML instead of guessing them -- guessing is how this silently broke.
        m_view = re.search(r"\bviewer_(\d+)\b", html)
        uid = m_view.group(1) if m_view else None
        vjs = f"viewer_{uid}" if uid else None

        # Let the viewer fill the column instead of sitting at a fixed 1150px.
        html = html.replace("width: 1150px", "width: 100%")

        if not pdb_text and vjs:
            # No server-side model: download it in the visitor's browser, then
            # re-apply the styling once the atoms have actually arrived.
            inject = (
                f"$3Dmol.download('url:{model_url}', {vjs}, {{}}, function() {{"
                f"{vjs}.setBackgroundColor('#0e1117');"
                f"{vjs}.setStyle({{}}, {{{style}:{{color:'#56657a',opacity:0.92}}}});"
                f"{vjs}.addStyle({{resi:335}}, {{sphere:{{color:'{ACCENT_RED}',radius:2.4}}}});"
                f"{vjs}.addStyle({{resi:335}}, {{stick:{{color:'{ACCENT_RED}',radius:0.5}}}});"
                f"{vjs}.addResLabels({{resi:335}}, {{fontColor:'white',"
                f"backgroundColor:'{ACCENT_RED}',fontSize:15,showBackground:true}});"
                f"{vjs}.zoomTo();"
                + (f"{vjs}.spin(true);" if spin else "")
                + f"{vjs}.render();"
                f"}});"
            )
            # Insert right after the final render() call inside the promise body.
            html = html.replace(f"{vjs}.render();", f"{vjs}.render();\n{inject}", 1)

        # If the 3Dmol CDN itself is unreachable, say so in the iframe rather
        # than leaving the audience staring at an empty grey box.
        html += (
            "<div id='bn3dfail' style=\"display:none;font-family:system-ui;"
            "color:#e6e9ef;background:#0e1117;padding:18px;border-radius:8px\">"
            "The 3Dmol.js viewer library could not be loaded from its CDN. "
            f"The AlphaFold model is still available at "
            f"<a style='color:#2E86DE' href='{model_url}' target='_blank'>{model_url}</a>."
            "</div>"
            "<script>setTimeout(function(){"
            "if(typeof $3Dmol==='undefined'){"
            "document.getElementById('bn3dfail').style.display='block';}"
            "},9000);</script>"
        )

        components.html(html, height=640, scrolling=False)

        st.caption(
            "Drag to rotate · scroll to zoom · right-drag to pan. "
            "Grey = the folded CPS1 enzyme, red sphere = residue 335."
        )
        if not pdb_text:
            st.info(
                "The structure is being downloaded directly by your browser because the "
                "AlphaFold API did not respond server-side. If the viewer stays blank, "
                "reload the page.",
                icon="ℹ️",
            )
    except Exception as exc:  # never let the 3D tab take the whole app down
        st.error(f"The 3D viewer could not be initialised: `{exc}`", icon="⚠️")
        st.markdown(f"The AlphaFold model is still viewable here: {model_url}")

    st.divider()
    b1, b2, b3 = st.columns(3)
    b1.metric("CPS1 length", "1,500 aa")
    b2.metric("Mutated residue", "Gln 335")
    b3.metric("Protein lost to p.Q335X", "~78%")
    b3.caption("1,165 of 1,500 residues never built")
    st.caption(
        "A premature stop at codon 335 truncates roughly the last 78% of the enzyme "
        "(1,500 − 335 = 1,165 residues never translated). One base out of 4,503 in the "
        "coding sequence — one letter — is the difference between a working enzyme and "
        "a newborn in intensive care. That is the single base this app designs a guide for."
    )

# =============================================================================
# FOOTER
# =============================================================================
st.divider()
st.caption(
    "**BaseEdit-Navigator** · built by Valerie Arismendy for the TKS Global Demo Day 2026 "
    "Focus Build, as the companion tool to *“Rewriting the Code of Life.”* "
    "Sequence data: Ensembl REST API. Structure: AlphaFold Protein Structure Database. "
    "Guide-scoring percentages are a simplified model for illustration and are not "
    "experimental measurements. This is an educational demonstration, not a clinical tool."
)
