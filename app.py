"""
MitoReach Web Interface — Ekker Lab, UT Austin
Wrapper around MitoReach2_Standalone.py + genome_parser.py.
No changes to the engine. Just pick species + coordinates and run.
"""

import streamlit as st
import subprocess
import sys
import os
import glob
import tempfile
import json
from pathlib import Path
from PIL import Image

# ── Paths ──────────────────────────────────────────────────────────────────
APP_DIR   = os.path.dirname(os.path.abspath(__file__))
SRC_DIR   = os.path.join(APP_DIR, 'mitoreach_source')
DATA_DIR  = os.path.join(APP_DIR, 'data')
VENV_PY   = sys.executable
ENGINE    = os.path.join(SRC_DIR, 'MitoReach2_Standalone.py')
PDB_FILE  = os.path.join(DATA_DIR, '9jo8.chimera.pdb')
RESULTS   = os.path.join(APP_DIR, 'results')
os.makedirs(RESULTS, exist_ok=True)

sys.path.insert(0, SRC_DIR)

GENOMES = {
    "🐟 Zebrafish (D. rerio)":  os.path.join(DATA_DIR, 'zebrafish_mtDNA.gb'),
    "🧑 Human (H. sapiens)":    os.path.join(DATA_DIR, 'human_mtDNA.gb'),
    "🐭 Mouse (M. musculus)":   os.path.join(DATA_DIR, 'mouse_mtDNA.gb'),
}

HEATMAP = {
    10: [13,39,81,95,99,99,96,86,45,16],
    11: [8,27,64,81,95,99,96,86,73,34,11],
    12: [4,17,45,64,81,95,96,86,73,55,24,7],
    13: [2,10,30,47,64,81,91,86,73,57,39,16,4],
    14: [1,5,18,31,47,64,78,82,73,58,41,26,10,2],
    15: [0,2,10,19,33,47,62,70,69,58,42,27,16,5,1],
    16: [0,1,5,10,20,33,46,56,59,55,43,28,17,9,3,0],
    17: [0,0,2,5,11,21,32,41,47,47,40,29,18,10,5,1,0],
    18: [0,0,1,2,5,12,20,28,35,37,34,28,18,10,5,2,0,0],
}

COMP = {'A':'T','T':'A','G':'C','C':'G','N':'N'}

# ── Page config ────────────────────────────────────────────────────────────
st.set_page_config(
    page_title="MitoReach — Ekker Lab",
    page_icon="🧬",
    layout="wide"
)

st.title("🧬 MitoReach 2.0")
st.caption("Ekker Lab · UT Austin · Select species and coordinates → run automatically")

# ── Genome loader (cached) ─────────────────────────────────────────────────
@st.cache_resource
def load_genome(path):
    from genome_parser import GenomeParser
    return GenomeParser(path)

# ── TC cytosine scanner ────────────────────────────────────────────────────
def find_tc_cytosines(seq, genome_start):
    """
    Find all TC cytosines in seq on BOTH strands.
    Returns list of (genomic_pos, spacer_strand, seq_index)
    """
    hits = []
    for i, base in enumerate(seq.upper()):
        # Forward strand: C with T before it
        if base == 'C' and i > 0 and seq[i-1].upper() == 'T':
            hits.append({'genomic_pos': genome_start + i, 'strand': 'forward', 'seq_idx': i})
        # Bottom strand: G with T after it on forward (→ TC on bottom strand)
        elif base == 'G' and i + 1 < len(seq) and seq[i+1].upper() == 'A':
            # Forward: GA → bottom strand: TC
            hits.append({'genomic_pos': genome_start + i, 'strand': 'bottom', 'seq_idx': i})
    return hits

def best_heatmap_score(seq, target_idx):
    """Find the best heatmap score for a TC cytosine at seq[target_idx]."""
    best = {'score': 0, 'spacer': '', 'spacer_len': 0, 'pos_in_spacer': 0}
    for L in range(10, 19):
        for tp in range(1, L+1):
            start = target_idx - (tp - 1)
            end = start + L
            if start < 0 or end > len(seq):
                continue
            score = HEATMAP[L][tp - 1]
            if score > best['score']:
                best = {'score': score, 'spacer': seq[start:end], 'spacer_len': L, 'pos_in_spacer': tp}
    return best

def score_label(s):
    if s >= 60: return "🟢 Permissive"
    elif s >= 40: return "🟡 Moderate"
    elif s >= 25: return "🟠 Low"
    else: return "🔴 Non-permissive"

# ══════════════════════════════════════════════════════════════════════════
# SIDEBAR — settings
# ══════════════════════════════════════════════════════════════════════════
with st.sidebar:
    st.header("⚙️ Settings")

    species = st.selectbox("Species:", list(GENOMES.keys()))
    genome_path = GENOMES[species]

    variant = st.radio("DddA variant:", ["DddA11 (any C)", "WT (TC-constrained)"], index=0)
    variant_flag = "WT" if variant.startswith("WT") else "DddA11"

    st.markdown("---")
    st.markdown("**Score guide:**")
    st.markdown("🟢 Permissive ≥ 60")
    st.markdown("🟡 Moderate 40–59")
    st.markdown("🟠 Low 25–39")
    st.markdown("🔴 Non-permissive < 25")
    st.markdown("---")
    st.caption(f"Engine: MitoReach2_Standalone.py\nTemplate: 9jo8.chimera.pdb")

# ══════════════════════════════════════════════════════════════════════════
# LOAD GENOME
# ══════════════════════════════════════════════════════════════════════════
try:
    genome = load_genome(genome_path)
    gene_list = sorted([g['name'] for g in genome.list_genes()])
except Exception as e:
    st.error(f"Could not load genome: {e}")
    st.stop()

# ══════════════════════════════════════════════════════════════════════════
# TABS
# ══════════════════════════════════════════════════════════════════════════
tab_run, tab_genes, tab_results = st.tabs([
    "▶ Run Analysis",
    "📋 Gene List",
    "📁 Past Results"
])

# ──────────────────────────────────────────────────────────────────────────
# TAB 1 — RUN ANALYSIS
# ──────────────────────────────────────────────────────────────────────────
with tab_run:
    st.subheader("Target Selection")

    input_mode = st.radio("Input by:", ["Gene name", "Genomic coordinates"], horizontal=True)

    coord_start, coord_end = None, None

    if input_mode == "Gene name":
        col_g1, col_g2 = st.columns([2, 1])
        with col_g1:
            gene_sel = st.selectbox("Select gene:", [""] + gene_list)
        with col_g2:
            flank = st.number_input("Flanking region (bp each side):", 0, 200, 50)

        if gene_sel:
            ginfo = genome.get_gene_info(gene_sel)
            if ginfo:
                coord_start = max(1, ginfo['start'] - flank)
                coord_end = min(genome.genome_length, ginfo['end'] + flank)
                st.info(f"**{gene_sel}** → {ginfo['start']}–{ginfo['end']} "
                        f"({ginfo['end']-ginfo['start']+1} bp) | "
                        f"Scanning: {coord_start}–{coord_end} (+{flank} bp flanks)")

    else:
        col_c1, col_c2 = st.columns(2)
        with col_c1:
            coord_start = st.number_input("Start (1-indexed):", 1, genome.genome_length, 1)
        with col_c2:
            coord_end = st.number_input("End (1-indexed):", 1, genome.genome_length, min(500, genome.genome_length))

    # ── Scan button ────────────────────────────────────────────────────────
    if coord_start and coord_end and coord_start < coord_end:
        region_seq = genome.extract_sequence(coord_start, coord_end)
        region_len = len(region_seq)

        st.markdown(f"**Region:** `{coord_start}–{coord_end}` ({region_len} bp)")

        # Quick TC scan
        tc_hits = find_tc_cytosines(region_seq, coord_start)

        if not tc_hits:
            st.warning("No TC cytosines found in this region (on either strand).")
        else:
            # Build quick-score table
            rows = []
            for hit in tc_hits:
                best = best_heatmap_score(region_seq, hit['seq_idx'])
                rows.append({
                    'Genomic Pos': hit['genomic_pos'],
                    'Strand': hit['strand'],
                    'Best Spacer': best['spacer'],
                    'Spacer Len': best['spacer_len'],
                    'C Pos in Spacer': best['pos_in_spacer'],
                    'Score (fast)': best['score'],
                    'Category': score_label(best['score']),
                    '_seq_idx': hit['seq_idx'],
                })

            import pandas as pd
            df = pd.DataFrame(rows).sort_values('Score (fast)', ascending=False).reset_index(drop=True)

            st.success(f"Found **{len(df)} TC cytosines** in this region.")
            st.dataframe(
                df.drop(columns=['_seq_idx']),
                use_container_width=True,
                height=min(400, 50 + len(df) * 35)
            )

            st.markdown("---")
            st.subheader("Run Full Physics Engine")
            st.markdown(
                "Select a target cytosine from the table above to run the full "
                "MitoReach physics engine (SASD + dimerization probability). "
                "This takes **~2–5 minutes** per target."
            )

            # Target selector
            target_options = [
                f"Pos {r['Genomic Pos']} ({r['Strand']} strand) — score {r['Score (fast)']} — {r['Best Spacer']}"
                for _, r in df.iterrows()
            ]
            selected_target = st.selectbox("Select target to run physics on:", target_options)
            selected_idx = target_options.index(selected_target)
            selected_row = df.iloc[selected_idx]

            # Run button
            col_run1, col_run2 = st.columns([1, 3])
            with col_run1:
                run_btn = st.button("▶ Run Physics Engine", type="primary")
            with col_run2:
                st.caption(f"Will run: sequence of {region_len} bp, target at position {selected_row['_seq_idx']} (0-indexed), variant={variant_flag}")

            if run_btn:
                seq_idx_0 = int(selected_row['_seq_idx'])  # 0-indexed for engine
                gpos = int(selected_row['Genomic Pos'])
                out_label = f"pos{gpos}_{variant_flag}"
                out_dir = os.path.join(RESULTS, out_label)
                os.makedirs(out_dir, exist_ok=True)

                cmd = [
                    VENV_PY, ENGINE,
                    "--sequence",    region_seq,
                    "--target-pos",  str(seq_idx_0),
                    "--variant",     variant_flag,
                    "--template",    PDB_FILE,
                    "--output-dir",  out_dir,
                    "--min-len",     "10",
                    "--max-len",     "18",
                ]

                with st.spinner(f"Running MitoReach physics on position {gpos}… (~2–5 min)"):
                    result = subprocess.run(
                        cmd,
                        capture_output=True,
                        text=True,
                        timeout=600
                    )

                if result.returncode != 0:
                    st.error("Engine returned an error:")
                    st.code(result.stderr[-2000:] if result.stderr else "(no output)")
                else:
                    st.success("✅ Run complete!")
                    st.code(result.stdout)

                    # Show results from output directory
                    target_subdir = os.path.join(out_dir, f"Target_{seq_idx_0}")
                    if os.path.isdir(target_subdir):
                        pngs = sorted(glob.glob(os.path.join(target_subdir, "*.png")))

                        if pngs:
                            st.subheader("Results")
                            # Show heatmap first
                            heatmap_png = [p for p in pngs if 'heatmap' in p]
                            profile_pngs = [p for p in pngs if 'profile' in p]

                            if heatmap_png:
                                st.markdown("**Structural landscape heatmap:**")
                                st.image(Image.open(heatmap_png[0]), use_container_width=True)

                            if profile_pngs:
                                st.markdown("**Favorability profiles by spacer length:**")
                                # Show in a 2-column grid
                                for i in range(0, len(profile_pngs), 2):
                                    c1, c2 = st.columns(2)
                                    with c1:
                                        img = Image.open(profile_pngs[i])
                                        st.image(img, caption=os.path.basename(profile_pngs[i]),
                                                 use_container_width=True)
                                    if i + 1 < len(profile_pngs):
                                        with c2:
                                            img2 = Image.open(profile_pngs[i+1])
                                            st.image(img2, caption=os.path.basename(profile_pngs[i+1]),
                                                     use_container_width=True)
                    else:
                        st.warning("Output directory not found. Check logs above.")
    else:
        if input_mode == "Gene name" and not gene_sel:
            st.info("👆 Select a gene to get started.")
        elif input_mode == "Genomic coordinates":
            st.info("👆 Enter start and end coordinates.")

# ──────────────────────────────────────────────────────────────────────────
# TAB 2 — GENE LIST
# ──────────────────────────────────────────────────────────────────────────
with tab_genes:
    st.subheader(f"Genes in {species} mitochondrial genome ({genome.genome_length} bp)")
    import pandas as pd
    gene_rows = []
    for g in genome.list_genes():
        gene_rows.append({
            'Gene': g['name'],
            'Start': g['start'],
            'End': g['end'],
            'Length (bp)': g['end'] - g['start'] + 1,
            'Strand': '+' if g.get('strand', 1) == 1 else '-',
            'Product': g.get('product', ''),
        })
    gdf = pd.DataFrame(gene_rows)
    st.dataframe(gdf, use_container_width=True, height=500)

# ──────────────────────────────────────────────────────────────────────────
# TAB 3 — PAST RESULTS
# ──────────────────────────────────────────────────────────────────────────
with tab_results:
    st.subheader("Previously run analyses")
    result_dirs = sorted(glob.glob(os.path.join(RESULTS, "*")), reverse=True)

    if not result_dirs:
        st.info("No results yet. Run an analysis in the ▶ Run Analysis tab.")
    else:
        for rdir in result_dirs:
            label = os.path.basename(rdir)
            pngs = sorted(glob.glob(os.path.join(rdir, "**", "*.png"), recursive=True))
            with st.expander(f"📂 {label} ({len(pngs)} plot(s))"):
                if pngs:
                    heatmaps = [p for p in pngs if 'heatmap' in p]
                    profiles = [p for p in pngs if 'profile' in p]

                    if heatmaps:
                        st.image(Image.open(heatmaps[0]), caption="Heatmap", use_container_width=True)

                    if profiles:
                        for i in range(0, len(profiles), 2):
                            c1, c2 = st.columns(2)
                            with c1:
                                st.image(Image.open(profiles[i]),
                                         caption=os.path.basename(profiles[i]),
                                         use_container_width=True)
                            if i+1 < len(profiles):
                                with c2:
                                    st.image(Image.open(profiles[i+1]),
                                             caption=os.path.basename(profiles[i+1]),
                                             use_container_width=True)
                else:
                    st.caption("No plots found in this result folder.")
