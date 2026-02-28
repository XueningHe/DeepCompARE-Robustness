import streamlit as st
import os
import glob
import re

# --- CONFIGURATION ---
st.set_page_config(layout="wide", page_title="Analysis Pipeline Visualization")

# Mapping assays to their respective tracks per cell type
ASSAY_TO_TRACK = {
    "CAGE": {"HepG2": "t0", "K562": "t1"},
    "DNase-seq": {"HepG2": "t2", "K562": "t3"},
    "STARR-seq": {"HepG2": "t4", "K562": "t5"},
    "SuRE-seq": {"HepG2": "t6", "K562": "t7"}
}

# Mapping Display Name -> Filename Suffix
COFACTOR_MAP = {
    "SWI/SNF": "SWI_SNF",
    "Mediator": "Mediator",
    "POLII": "POLII",
    "TFIIF": "TFIIF",
    "TFIID": "TFIID",
    "BRD4": "BRD4",
    "TFIIH": "TFIIH",
    "TFIIB": "TFIIB",
    "TFIIE": "TFIIE"
}

def get_all_scenarios():
    """Parses the filesystem to find available result scenarios."""
    base_dirs = ["results_cres_hepg2", "results_cres_k562"]
    scenarios = []
    for b_dir in base_dirs:
        if not os.path.exists(b_dir): continue
        sub_dirs = [d for d in os.listdir(b_dir) if os.path.isdir(os.path.join(b_dir, d))]
        for s_dir in sub_dirs:
            thresh_match = re.search(r"thresh_(\d+)", s_dir)
            if "remap_subset" in s_dir:
                subset_type = "Subset"
            elif "all_motifs" in s_dir:
                subset_type = "All Motifs"
            else:
                continue
            cell_type = "HepG2" if "hepg2" in b_dir else "K562"
            scenarios.append({
                "cell_type": cell_type,
                "threshold": thresh_match.group(1) if thresh_match else "unknown",
                "subset": subset_type,
                "full_path": os.path.join(b_dir, s_dir, "Plots")
            })
    return scenarios

# --- SIDEBAR ---
st.sidebar.header("View Settings")
selected_assay = st.sidebar.selectbox("Select Assay", list(ASSAY_TO_TRACK.keys()))

plot_types = [
    "cofactor_recruitment",
    "coop_score_hist", 
    "ppi_enrichment",
    "coop_score_heatmap",
    "motif_gc_by_cooperativity",
    "cooperativity_vs_importance",
    "coop_by_tf_pair_family",
    "coop_score_within_tf_family",
    "interaction_decay", 
    "null",
    "cell_specificity", 
    "usf_pfs", 
    "coop_by_dbd", 
    "motif_distance_by_category",
]
selected_plot_theme = st.sidebar.selectbox("Select Plot Theme", plot_types)

# Show cofactor selector ONLY if relevant
selected_cofactor_suffix = None
if selected_plot_theme == "cofactor_recruitment":
    cofactor_display = st.sidebar.selectbox("Select Cofactor", list(COFACTOR_MAP.keys()))
    selected_cofactor_suffix = COFACTOR_MAP[cofactor_display]

st.sidebar.header("Filter Conditions")
scenarios = get_all_scenarios()
all_cells = sorted(list(set(s["cell_type"] for s in scenarios)))
all_thresh = sorted(list(set(s["threshold"] for s in scenarios)))
all_subsets = sorted(list(set(s["subset"] for s in scenarios)))

selected_cells = st.sidebar.multiselect("Cell Type", all_cells, default=all_cells)
selected_thresh = st.sidebar.multiselect("Threshold", all_thresh, default=all_thresh)
selected_subsets = st.sidebar.multiselect("Subset Type", all_subsets, default=all_subsets)

# --- MAIN DISPLAY ---
st.title(f"📊 Robustness Analysis: {selected_assay}")

filtered_scenarios = [
    s for s in scenarios 
    if s["cell_type"] in selected_cells 
    and s["threshold"] in selected_thresh 
    and s["subset"] in selected_subsets
]

if not filtered_scenarios:
    st.warning("No data found for the selected filters.")
else:
    for cell in selected_cells:
        st.header(f"Cell Type: {cell}")
        track_id = ASSAY_TO_TRACK[selected_assay].get(cell)
        cell_scenarios = [s for s in filtered_scenarios if s["cell_type"] == cell]
        
        if not cell_scenarios: continue

        cols = st.columns(len(cell_scenarios))
        
        for idx, sc in enumerate(cell_scenarios):
            with cols[idx]:
                st.subheader(f"Thresh: {sc['threshold']} | {sc['subset']}")
                
                matches = []
                # Case 1: Cofactor Recruitment (Specific suffix)
                if selected_plot_theme == "cofactor_recruitment" and selected_cofactor_suffix:
                    fname = f"{selected_plot_theme}_{track_id}_{selected_cofactor_suffix}.png"
                    path = os.path.join(sc["full_path"], fname)
                    if os.path.exists(path):
                        matches.append(path)
                
                # Case 2: General Plot Themes (Wildcard for track)
                else:
                    img_pattern = os.path.join(sc["full_path"], f"{selected_plot_theme}_{track_id}*.png")
                    matches = glob.glob(img_pattern)
                    
                    # Case 3: Track-independent fallback (e.g. null.png)
                    if not matches:
                        fallback_path = os.path.join(sc["full_path"], f"{selected_plot_theme}.png")
                        if os.path.exists(fallback_path):
                            matches.append(fallback_path)

                if matches:
                    # Limit to 2 for general, 1 for specific cofactor
                    limit = 1 if selected_cofactor_suffix else 2
                    for match in matches[:limit]:
                        st.image(match, use_container_width=True)
                        st.caption(os.path.basename(match))
                else:
                    st.error(f"Missing: {selected_plot_theme} ({track_id})")
        st.divider()