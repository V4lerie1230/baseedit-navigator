# BaseEdit-Navigator

**Live app:** [baseedit-navigator.streamlit.app](https://baseedit-navigator.streamlit.app)

Companion computational build for my TKS Focus article, *"Rewriting the Code of Life: How CRISPR Gene Therapies Are Moving From Lab to Patient."*

## Why I built this

While researching how doctors built a bespoke CRISPR base-editing therapy for Baby KJ Muldoon in six months—and why approved treatments like Casgevy still cost ~$2.2M—one bottleneck kept coming up: we cannot scale personalized gene therapy if we rebuild every component from scratch for each patient.

The platform argument is simple: keep the base editor and lipid nanoparticle (LNP) delivery system constant, and treat the 20-nucleotide guide RNA (gRNA) as a programmable software payload. This app demonstrates that sequence-design step in real time.

## What it does

1. **Baby KJ (`CPS1` Q335X) Simulation:** Pulls the human *CPS1* coding sequence from the Ensembl REST API, models KJ's exact `c.1003C>T` (`CAG` to `TAG`) premature stop mutation, and scans antisense gRNA candidates. It compares standard SpCas9 (`NGG` PAM) against the engineered `ABE8e-NGC` editor used in his treatment, showing how `NGC` places the target adenine inside the optimal editing window (positions 4–8) while flagging nearby bystander adenines.
2. **Custom Sequence & Therapy Benchmark:** Lets you test guide candidates across the three clinical targets covered in my article (*CPS1*, *PCSK9* / VERVE-102, and *BCL11A* / Casgevy) or paste your own DNA sequence to check editing windows and bystander risk.
3. **3D Structural Viewer (`CPS1` GLN335):** Fetches the human CPS1 structure (`P31327`) from the AlphaFold Database and highlights residue 335 in red to show where the untreated protein truncates.

## Data vs. Model Estimates

* **Real biological data:** Coding sequences, codon translations, PAM positions, and 3D protein coordinates are pulled from Ensembl and AlphaFold/UniProt.
* **Simplified scoring:** Window efficiency and bystander risk percentages are heuristic approximations used to show how guide-selection trade-offs work—they are not wet-lab editing measurements.


-Valerie Arismendy — TKS Virtual Innovate '26
