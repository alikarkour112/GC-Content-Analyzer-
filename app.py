import io
import json
import re
from collections import Counter
from datetime import datetime

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
from Bio import SeqIO
from Bio.Seq import Seq


# ============================================================
# 1. APPLICATION CONFIGURATION
# ============================================================

st.set_page_config(
    page_title="GC Content Analyzer",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded"
)

COLORS = {
    "navy": "#102A43",
    "blue": "#2563EB",
    "teal": "#14B8A6",
    "background": "#F4F7FB",
    "white": "#FFFFFF",
    "text": "#243447",
    "muted": "#64748B",
    "border": "#D9E2EC",
    "green": "#16A34A",
    "orange": "#EA580C",
    "red": "#DC2626",
    "purple": "#7C3AED"
}

st.markdown("""
<style>
    @import url('https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700;800&display=swap');

    html, body, [class*="css"] {
        font-family: 'Inter', sans-serif;
        color: #243447;
    }

    .stApp {
        background-color: #F4F7FB;
    }

    [data-testid="stSidebar"] {
        background-color: #102A43;
    }

    [data-testid="stSidebar"] * {
        color: #FFFFFF !important;
    }

    [data-testid="stSidebar"] [data-testid="stMarkdownContainer"] p {
        color: #E2E8F0 !important;
    }

    .block-container {
        padding-top: 1.7rem;
        padding-bottom: 2.5rem;
        max-width: 1500px;
    }

    .section-title {
        color: #102A43;
        font-size: 1.15rem;
        font-weight: 700;
        margin-top: 1rem;
        margin-bottom: 0.8rem;
    }

    .metric-card {
        background: #FFFFFF;
        border: 1px solid #D9E2EC;
        border-radius: 12px;
        padding: 17px 18px;
        min-height: 112px;
        box-shadow: 0 2px 8px rgba(16,42,67,0.035);
    }

    .metric-label {
        color: #64748B;
        font-size: 0.82rem;
        font-weight: 600;
        margin-bottom: 9px;
    }

    .metric-value {
        color: #102A43;
        font-size: 1.7rem;
        font-weight: 800;
        line-height: 1.2;
    }

    .metric-subtitle {
        color: #64748B;
        font-size: 0.75rem;
        margin-top: 6px;
    }

    .info-card {
        background: #FFFFFF;
        border: 1px solid #D9E2EC;
        border-radius: 12px;
        padding: 16px;
        margin-bottom: 12px;
    }

    .small-note {
        color: #64748B;
        font-size: 0.83rem;
    }

    div[data-testid="stTabs"] button {
        font-weight: 600;
    }

    div[data-testid="stDownloadButton"] button {
        border-radius: 8px;
        font-weight: 600;
    }

    .stButton > button {
        border-radius: 8px;
        font-weight: 600;
        min-height: 42px;
    }

    [data-testid="stDataFrame"] {
        border: 1px solid #D9E2EC;
        border-radius: 9px;
    }

    hr {
        border-color: #D9E2EC;
    }
</style>
""", unsafe_allow_html=True)


# ============================================================
# 2. SCIENTIFIC CONSTANTS
# ============================================================

DNA_BASES = set("ACGT")
RNA_BASES = set("ACGU")

IUPAC_DNA = set("ACGTRYSWKMBDHVN")
IUPAC_RNA = set("ACGURYSWKMBDHVN")

CANONICAL_BASES = set("ACGTU")

BASE_COLORS = {
    "A": "#2563EB",
    "T": "#EA580C",
    "U": "#EA580C",
    "G": "#16A34A",
    "C": "#7C3AED",
    "Ambiguous": "#94A3B8"
}


# ============================================================
# 3. SCIENTIFIC FUNCTIONS
# ============================================================

def clean_sequence(sequence):
    """Remove whitespace and normalize nucleotide sequence."""
    sequence = re.sub(r"\s+", "", str(sequence))
    sequence = sequence.upper()

    if not sequence:
        raise ValueError("The sequence is empty.")

    return sequence


def detect_sequence_type(sequence):
    """Identify DNA or RNA based on nucleotide symbols."""
    if "T" in sequence and "U" in sequence:
        raise ValueError(
            "The sequence contains both T and U. "
            "Please provide a consistent DNA or RNA sequence."
        )

    if "U" in sequence:
        return "RNA"

    return "DNA"


def validate_sequence(sequence):
    """Validate IUPAC nucleotide symbols."""
    sequence = clean_sequence(sequence)
    sequence_type = detect_sequence_type(sequence)

    allowed = IUPAC_RNA if sequence_type == "RNA" else IUPAC_DNA

    invalid = sorted(set(sequence) - allowed)

    if invalid:
        raise ValueError(
            f"Invalid nucleotide symbols detected: {', '.join(invalid)}"
        )

    return sequence, sequence_type


def classify_gc(gc, low_threshold, high_threshold):
    """Classify GC content using user-defined thresholds."""
    if gc < low_threshold:
        return "Low GC"

    if gc <= high_threshold:
        return "Intermediate GC"

    return "High GC"


def calculate_sequence_metrics(
    sequence,
    sequence_id,
    low_threshold=35,
    high_threshold=65
):
    """
    Calculate nucleotide composition and GC-related statistics.

    GC% = (G + C) / (A + T + G + C) * 100

    Ambiguous nucleotides are excluded from the canonical
    nucleotide denominator.
    """

    sequence, sequence_type = validate_sequence(sequence)

    counts = Counter(sequence)

    length = len(sequence)

    A = counts.get("A", 0)
    T = counts.get("T", 0)
    U = counts.get("U", 0)
    G = counts.get("G", 0)
    C = counts.get("C", 0)

    AT = T + U
    GC = G + C

    canonical_count = A + AT + GC
    ambiguous_count = length - canonical_count

    if canonical_count == 0:
        raise ValueError(
            f"{sequence_id}: No canonical nucleotides were found."
        )

    gc_percent = GC / canonical_count * 100
    at_percent = AT / canonical_count * 100

    gc_skew = (G - C) / GC if GC > 0 else np.nan

    at_skew = (A - AT) / (A + AT) if (A + AT) > 0 else np.nan

    gc_at_ratio = GC / AT if AT > 0 else np.nan

    composition = {
        "A": A,
        "T": T,
        "U": U,
        "G": G,
        "C": C,
        "Ambiguous": ambiguous_count
    }

    percentages = {
        base: count / length * 100
        for base, count in composition.items()
    }

    return {
        "Sequence ID": sequence_id,
        "Sequence Type": sequence_type,
        "Length": length,
        "Canonical Bases": canonical_count,
        "Ambiguous Bases": ambiguous_count,
        "A": A,
        "T": T,
        "U": U,
        "G": G,
        "C": C,
        "GC Count": GC,
        "AT Count": AT,
        "GC Content (%)": gc_percent,
        "AT Content (%)": at_percent,
        "GC/AT Ratio": gc_at_ratio,
        "GC Skew": gc_skew,
        "AT Skew": at_skew,
        "GC Classification": classify_gc(
            gc_percent,
            low_threshold,
            high_threshold
        ),
        "Sequence": sequence,
        "Composition": composition,
        "Percentages": percentages
    }


def calculate_gc_skew(sequence):
    """Calculate GC skew for a sequence."""
    counts = Counter(sequence)

    G = counts.get("G", 0)
    C = counts.get("C", 0)

    return (G - C) / (G + C) if G + C > 0 else np.nan


def sliding_window_analysis(sequence, window_size, step_size):
    """
    Calculate GC content and GC skew across overlapping windows.

    Windows containing no canonical bases are reported as NaN.
    """

    results = []

    sequence_length = len(sequence)

    if window_size > sequence_length:
        return pd.DataFrame()

    for start in range(0, sequence_length - window_size + 1, step_size):

        end = start + window_size

        window = sequence[start:end]

        counts = Counter(window)

        G = counts.get("G", 0)
        C = counts.get("C", 0)
        A = counts.get("A", 0)
        T = counts.get("T", 0)
        U = counts.get("U", 0)

        canonical = A + T + U + G + C
        GC = G + C

        gc_percent = (
            GC / canonical * 100
            if canonical > 0 else np.nan
        )

        gc_skew = (
            (G - C) / GC
            if GC > 0 else np.nan
        )

        results.append({
            "Window": len(results) + 1,
            "Start": start + 1,
            "End": end,
            "Midpoint": (start + end) / 2,
            "GC Count": GC,
            "Canonical Bases": canonical,
            "GC Content (%)": gc_percent,
            "GC Skew": gc_skew
        })

    return pd.DataFrame(results)


def cumulative_gc_skew(sequence):
    """
    Calculate cumulative GC skew.

    Cumulative GC skew is the running sum of G-C differences
    divided by the total number of G and C bases encountered.
    """

    cumulative = 0
    gc_total = 0

    positions = []
    values = []

    for i, base in enumerate(sequence):

        if base == "G":
            cumulative += 1
            gc_total += 1

        elif base == "C":
            cumulative -= 1
            gc_total += 1

        positions.append(i + 1)

        values.append(
            cumulative / gc_total
            if gc_total > 0 else np.nan
        )

    return pd.DataFrame({
        "Position": positions,
        "Cumulative GC Skew": values
    })


def calculate_codon_gc(sequence):
    """
    Calculate GC1, GC2 and GC3 for a coding sequence.

    The input must be an explicitly designated coding sequence.
    Ambiguous codons are excluded from positional calculations.
    """

    sequence, sequence_type = validate_sequence(sequence)

    if sequence_type != "DNA":
        raise ValueError(
            "GC1, GC2 and GC3 analysis requires a DNA coding sequence."
        )

    if len(sequence) % 3 != 0:
        raise ValueError(
            "Coding sequence length must be divisible by three."
        )

    gc_positions = [0, 0, 0]
    total_positions = [0, 0, 0]
    valid_codons = 0

    for i in range(0, len(sequence), 3):

        codon = sequence[i:i + 3]

        if any(base not in DNA_BASES for base in codon):
            continue

        valid_codons += 1

        for position, base in enumerate(codon):

            total_positions[position] += 1

            if base in ("G", "C"):
                gc_positions[position] += 1

    if valid_codons == 0:
        raise ValueError(
            "No unambiguous codons are available for analysis."
        )

    return {
        "GC1 (%)": gc_positions[0] / total_positions[0] * 100,
        "GC2 (%)": gc_positions[1] / total_positions[1] * 100,
        "GC3 (%)": gc_positions[2] / total_positions[2] * 100,
        "Valid Codons": valid_codons,
        "Excluded Codons": len(sequence) // 3 - valid_codons
    }


# ============================================================
# 4. INPUT FILE PROCESSING
# ============================================================

def parse_uploaded_file(uploaded_file):

    original_filename = uploaded_file.name
    filename = original_filename.lower()
    content = uploaded_file.getvalue()

    sequences = []

    if filename.endswith((".fasta", ".fa", ".fas", ".fna", ".ffn")):

        records = SeqIO.parse(
            io.StringIO(content.decode("utf-8-sig")),
            "fasta"
        )

    elif filename.endswith((".gb", ".gbk", ".genbank")):

        records = SeqIO.parse(
            io.StringIO(content.decode("utf-8-sig")),
            "genbank"
        )

    else:
        raise ValueError(
            "Unsupported format. Upload FASTA or GenBank files."
        )

    for record in records:

        sequence = str(record.seq)

        if not sequence:
            continue

        sequence, sequence_type = validate_sequence(sequence)
        original_id = str(record.id)

        sequences.append({
            "id": f"{original_filename} | {original_id}",
            "original_id": original_id,
            "source_file": original_filename,
            "description": str(record.description),
            "sequence": sequence,
            "type": sequence_type
        })

    if not sequences:
        raise ValueError(
            "No valid nucleotide sequences were found in the file."
        )

    return sequences


def parse_raw_sequence(sequence):

    sequence, sequence_type = validate_sequence(sequence)

    return [{
        "id": "Input_Sequence",
        "original_id": "Input_Sequence",
        "source_file": "Pasted sequence",
        "description": "Manually entered sequence",
        "sequence": sequence,
        "type": sequence_type
    }]


# ============================================================
# 5. EXPORT FUNCTIONS
# ============================================================

def create_csv(results_df):
    return results_df.to_csv(index=False).encode("utf-8")


def create_excel(results_df, window_df, codon_df):

    output = io.BytesIO()

    with pd.ExcelWriter(output, engine="openpyxl") as writer:

        results_df.to_excel(
            writer,
            sheet_name="GC Summary",
            index=False
        )

        if not window_df.empty:
            window_df.to_excel(
                writer,
                sheet_name="Sliding Window",
                index=False
            )

        if not codon_df.empty:
            codon_df.to_excel(
                writer,
                sheet_name="Codon GC",
                index=False
            )

    return output.getvalue()


def create_json(results):

    export_results = []

    for result in results:

        item = {
            key: value
            for key, value in result.items()
            if key not in ("Sequence", "Composition", "Percentages")
        }

        item["Nucleotide Composition"] = result["Composition"]
        item["Nucleotide Percentages"] = result["Percentages"]

        for key, value in item.items():
            if isinstance(value, (np.integer,)):
                item[key] = int(value)
            elif isinstance(value, (np.floating, float)):
                item[key] = (
                    float(value) if np.isfinite(value) else None
                )

        export_results.append(item)

    return json.dumps(
        export_results,
        indent=4,
        allow_nan=False
    ).encode("utf-8")


def create_text_report(results, window_size, step_size):

    lines = [
        "GC CONTENT ANALYZER",
        "=" * 55,
        f"Report generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}",
        f"Sequences analyzed: {len(results)}",
        "",
        "SEQUENCE RESULTS",
        "-" * 55
    ]

    for result in results:

        lines.extend([
            f"Sequence ID: {result['Sequence ID']}",
            f"Type: {result['Sequence Type']}",
            f"Length: {result['Length']} bp/nt",
            f"GC Content: {result['GC Content (%)']:.4f}%",
            f"AT Content: {result['AT Content (%)']:.4f}%",
            f"GC Skew: {result['GC Skew']:.4f}"
            if np.isfinite(result["GC Skew"])
            else "GC Skew: N/A",
            f"GC Classification: {result['GC Classification']}",
            f"Ambiguous Bases: {result['Ambiguous Bases']}",
            ""
        ])

    lines.extend([
        "SLIDING WINDOW PARAMETERS",
        "-" * 55,
        f"Window size: {window_size}",
        f"Step size: {step_size}",
        "",
        "METHODOLOGY",
        "-" * 55,
        "GC (%) = (G + C) / (A + T + G + C) x 100",
        "GC Skew = (G - C) / (G + C)",
        "Ambiguous nucleotides are excluded from GC denominators.",
        "GC1, GC2 and GC3 are calculated from complete,",
        "unambiguous coding codons only."
    ])

    return "\n".join(lines).encode("utf-8")


# ============================================================
# 6. VISUALIZATION FUNCTIONS
# ============================================================

def composition_chart(result):

    composition = result["Composition"]

    bases = [
        base for base in ["A", "T", "U", "G", "C", "Ambiguous"]
        if composition[base] > 0
    ]

    values = [composition[base] for base in bases]

    colors = [BASE_COLORS[base] for base in bases]

    fig = go.Figure(
        data=[
            go.Pie(
                labels=bases,
                values=values,
                hole=0.58,
                marker=dict(
                    colors=colors,
                    line=dict(color="white", width=2)
                ),
                textinfo="label+percent",
                hovertemplate=(
                    "%{label}<br>"
                    "Count: %{value}<br>"
                    "Percentage: %{percent}<extra></extra>"
                )
            )
        ]
    )

    fig.update_layout(
        title="Nucleotide Composition",
        height=390,
        showlegend=True,
        legend=dict(orientation="h", y=-0.12),
        margin=dict(l=10, r=10, t=55, b=45),
        paper_bgcolor="white"
    )

    return fig


def gc_distribution_chart(window_df):

    fig = go.Figure()

    fig.add_trace(
        go.Scatter(
            x=window_df["Midpoint"],
            y=window_df["GC Content (%)"],
            mode="lines",
            name="GC Content",
            line=dict(color=COLORS["blue"], width=2),
            fill="tozeroy",
            fillcolor="rgba(37,99,235,0.08)"
        )
    )

    fig.update_layout(
        title="GC Content Across Sequence Positions",
        xaxis_title="Sequence Position (nt)",
        yaxis_title="GC Content (%)",
        height=420,
        hovermode="x unified",
        paper_bgcolor="white",
        plot_bgcolor="white",
        margin=dict(l=20, r=20, t=55, b=45)
    )

    fig.update_yaxes(
        range=[0, 100],
        gridcolor="#E2E8F0"
    )

    fig.update_xaxes(gridcolor="#E2E8F0")

    return fig


def gc_skew_chart(window_df):

    fig = go.Figure()

    fig.add_trace(
        go.Bar(
            x=window_df["Midpoint"],
            y=window_df["GC Skew"],
            marker_color=[
                COLORS["teal"] if value >= 0 else COLORS["orange"]
                for value in window_df["GC Skew"].fillna(0)
            ],
            name="GC Skew",
            hovertemplate=(
                "Position: %{x}<br>"
                "GC Skew: %{y:.4f}<extra></extra>"
            )
        )
    )

    fig.add_hline(
        y=0,
        line_dash="dash",
        line_color="#64748B"
    )

    fig.update_layout(
        title="GC Skew Across Sequence Positions",
        xaxis_title="Sequence Position (nt)",
        yaxis_title="GC Skew",
        height=390,
        paper_bgcolor="white",
        plot_bgcolor="white",
        margin=dict(l=20, r=20, t=55, b=45)
    )

    return fig


def cumulative_skew_chart(cumulative_df):

    fig = go.Figure()

    fig.add_trace(
        go.Scatter(
            x=cumulative_df["Position"],
            y=cumulative_df["Cumulative GC Skew"],
            mode="lines",
            name="Cumulative GC Skew",
            line=dict(color=COLORS["purple"], width=2)
        )
    )

    fig.add_hline(
        y=0,
        line_dash="dash",
        line_color="#94A3B8"
    )

    fig.update_layout(
        title="Cumulative GC Skew",
        xaxis_title="Sequence Position (nt)",
        yaxis_title="Cumulative GC Skew",
        height=420,
        paper_bgcolor="white",
        plot_bgcolor="white",
        hovermode="x unified",
        margin=dict(l=20, r=20, t=55, b=45)
    )

    return fig


def comparison_chart(results_df):

    fig = px.bar(
        results_df,
        x="Sequence ID",
        y="GC Content (%)",
        color="GC Classification",
        color_discrete_map={
            "Low GC": "#EA580C",
            "Intermediate GC": "#2563EB",
            "High GC": "#16A34A"
        },
        text_auto=".2f",
        title="GC Content Comparison Between Sequences"
    )

    fig.update_layout(
        xaxis_title="Sequence",
        yaxis_title="GC Content (%)",
        yaxis=dict(range=[0, 100]),
        height=450,
        paper_bgcolor="white",
        plot_bgcolor="white"
    )

    return fig


def codon_position_chart(codon_results):

    df = pd.DataFrame({
        "Codon Position": ["GC1", "GC2", "GC3"],
        "GC Content (%)": [
            codon_results["GC1 (%)"],
            codon_results["GC2 (%)"],
            codon_results["GC3 (%)"]
        ]
    })

    fig = px.bar(
        df,
        x="Codon Position",
        y="GC Content (%)",
        color="Codon Position",
        text_auto=".2f",
        title="GC Content at Codon Positions"
    )

    fig.update_layout(
        showlegend=False,
        yaxis=dict(range=[0, 100]),
        xaxis_title="Codon Position",
        yaxis_title="GC Content (%)",
        height=370,
        paper_bgcolor="white",
        plot_bgcolor="white"
    )

    return fig


# ============================================================
# 7. INTERFACE COMPONENTS
# ============================================================

def metric_card(label, value, subtitle=""):

    st.markdown(
        f"""
        <div class="metric-card">
            <div class="metric-label">{label}</div>
            <div class="metric-value">{value}</div>
            <div class="metric-subtitle">{subtitle}</div>
        </div>
        """,
        unsafe_allow_html=True
    )


def section_title(title):
    st.markdown(
        f'<div class="section-title">{title}</div>',
        unsafe_allow_html=True
    )


def format_number(value, digits=2):

    if pd.isna(value):
        return "N/A"

    return f"{value:.{digits}f}"


# ============================================================
# 8. SIDEBAR
# ============================================================

with st.sidebar:

    st.markdown("## GC Content Analyzer")

    st.caption("Nucleotide composition and GC distribution")

    st.divider()

    st.markdown("### Analysis Settings")

    low_threshold = st.slider(
        "Low GC threshold (%)",
        min_value=0,
        max_value=100,
        value=35
    )

    high_threshold = st.slider(
        "High GC threshold (%)",
        min_value=0,
        max_value=100,
        value=65
    )

    if low_threshold >= high_threshold:
        st.warning(
            "High GC threshold must be greater than low GC threshold."
        )

    st.divider()

    st.markdown("### Sliding Window")

    window_size = st.number_input(
        "Window size (nt)",
        min_value=10,
        max_value=1000000,
        value=100,
        step=10
    )

    step_size = st.number_input(
        "Step size (nt)",
        min_value=1,
        max_value=1000000,
        value=25,
        step=5
    )

    st.divider()

    st.markdown("### About")

    st.caption(
        "This application calculates nucleotide composition, "
        "GC content, GC skew, sliding-window GC distribution, "
        "and coding-sequence GC positional statistics."
    )

    st.caption("Scientific sequence analysis | Streamlit")
    # ============================================================
# 9. MAIN INPUT WORKSPACE
# ============================================================

st.title("GC Content Analyzer")

st.caption(
    "Analyze nucleotide composition, GC percentage, "
    "GC skew, and GC distribution across biological sequences."
)

st.divider()

tab_input, tab_help = st.tabs([
    "Sequence Input",
    "Methodology & Help"
])

sequences = []

with tab_input:

    input_method = st.radio(
        "Select input method",
        [
            "Upload Biological File",
            "Paste Sequence"
        ],
        horizontal=True
    )

    if input_method == "Upload Biological File":

        uploaded_files = st.file_uploader(
            "Upload FASTA or GenBank files",
            type=["fasta", "fa", "fas", "fna", "ffn", "gb", "gbk", "genbank"],
            accept_multiple_files=True,
            help="Select and upload multiple FASTA/GenBank files in one batch."
        )

        if uploaded_files:

            file_errors = []
            sequences = []

            for uploaded_file in uploaded_files:
                try:
                    file_sequences = parse_uploaded_file(uploaded_file)
                    sequences.extend(file_sequences)
                except Exception as error:
                    file_errors.append(f"{uploaded_file.name}: {error}")

            if sequences:
                st.success(
                    f"Successfully loaded {len(sequences)} sequence(s) "
                    f"from {len(uploaded_files) - len(file_errors)} file(s)."
                )

                preview_df = pd.DataFrame([
                    {
                        "Source File": s.get("source_file", ""),
                        "Sequence ID": s.get("original_id", s["id"]),
                        "Description": s["description"],
                        "Type": s["type"],
                        "Length": len(s["sequence"])
                    }
                    for s in sequences
                ])

                st.dataframe(
                    preview_df,
                    use_container_width=True,
                    hide_index=True
                )

            for file_error in file_errors:
                st.error(f"File processing error: {file_error}")

            if not sequences and not file_errors:
                st.warning("No valid sequences were found in the uploaded files.")

    else:

        raw_sequence = st.text_area(
            "Enter DNA or RNA sequence",
            height=180,
            placeholder=(
                ">Sequence_1\n"
                "ATGCGCGATCGATCGATCGATCG"
            )
        )

        if raw_sequence.strip():

            try:
                if raw_sequence.lstrip().startswith(">"):

                    records = list(
                        SeqIO.parse(
                            io.StringIO(raw_sequence),
                            "fasta"
                        )
                    )

                    if not records:
                        raise ValueError("No FASTA records were found.")

                    sequences = []

                    for record in records:

                        seq, seq_type = validate_sequence(
                            str(record.seq)
                        )

                        sequences.append({
                            "id": record.id,
                            "original_id": record.id,
                            "source_file": "Pasted FASTA",
                            "description": record.description,
                            "sequence": seq,
                            "type": seq_type
                        })

                else:
                    sequences = parse_raw_sequence(raw_sequence)

                st.success(
                    f"Loaded {len(sequences)} sequence(s) successfully."
                )

            except Exception as error:
                st.error(f"Sequence validation error: {error}")


with tab_help:

    section_title("Scientific Methodology")

    st.markdown("""
    **1. GC Content**

    GC content represents the percentage of guanine and cytosine
    among canonical nucleotides.

    \\[
    GC\\% = \\frac{G+C}{A+T+G+C}\\times100
    \\]

    For RNA, U replaces T.

    **2. AT Content**

    \\[
    AT\\% = \\frac{A+T}{A+T+G+C}\\times100
    \\]

    For RNA, use A+U instead of A+T.

    **3. GC Skew**

    \\[
    GC\\ Skew = \\frac{G-C}{G+C}
    \\]

    Positive values indicate more G than C, while negative values
    indicate more C than G.

    **4. Cumulative GC Skew**

    The cumulative value tracks the running difference between G
    and C, normalized by the number of G and C bases encountered.

    **5. Sliding Window Analysis**

    A sequence is divided into overlapping windows. GC content
    and GC skew are calculated independently for each window.

    **6. GC1, GC2 and GC3**

    These represent GC percentages at the first, second and third
    nucleotide positions of complete coding codons, respectively.
    Only unambiguous codons are included.
    """)

    st.info(
        "GC content alone cannot establish evolutionary relationships, "
        "pathogenicity, host adaptation, or viral family identity. "
        "Interpret comparative results in their biological context."
    )


# ============================================================
# 10. RUN ANALYSIS
# ============================================================

if low_threshold >= high_threshold:
    st.warning("Correct the GC classification thresholds before analysis.")
    st.stop()

if not sequences:

    st.info(
        "Upload a FASTA/GenBank file or paste a nucleotide sequence "
        "to begin the analysis."
    )

    st.stop()


if st.button(
    "Run GC Content Analysis",
    type="primary",
    use_container_width=True
):

    try:

        results = []

        for item in sequences:

            result = calculate_sequence_metrics(
                item["sequence"],
                item["id"],
                low_threshold,
                high_threshold
            )

            result["Description"] = item["description"]
            result["Source File"] = item.get("source_file", "")
            result["Original Sequence ID"] = item.get(
                "original_id", item["id"]
            )

            results.append(result)

        st.session_state["gc_results"] = results
        st.session_state["gc_sequences"] = sequences

    except Exception as error:

        st.error(f"Analysis failed: {error}")

        st.stop()


# ============================================================
# 11. RESULTS
# ============================================================

if "gc_results" in st.session_state:

    results = st.session_state["gc_results"]

    sequences = st.session_state["gc_sequences"]

    results_df = pd.DataFrame([
        {
            key: value
            for key, value in result.items()
            if key not in ("Sequence", "Composition", "Percentages")
        }
        for result in results
    ])

    first_result = results[0]

    section_title("Analysis Overview")

    total_sequences = len(results)

    average_gc = np.mean([
        result["GC Content (%)"]
        for result in results
    ])

    average_length = np.mean([
        result["Length"]
        for result in results
    ])

    average_skew_values = [
        result["GC Skew"]
        for result in results
        if np.isfinite(result["GC Skew"])
    ]

    average_skew = (
        np.mean(average_skew_values)
        if average_skew_values else np.nan
    )

    col1, col2, col3, col4 = st.columns(4)

    with col1:
        metric_card(
            "Sequences Analyzed",
            f"{total_sequences:,}",
            "Total nucleotide records"
        )

    with col2:
        metric_card(
            "Average GC Content",
            f"{average_gc:.2f}%",
            "Across all sequences"
        )

    with col3:
        metric_card(
            "Average Length",
            f"{average_length:,.0f}",
            "Nucleotides per sequence"
        )

    with col4:
        metric_card(
            "Average GC Skew",
            format_number(average_skew, 4),
            "Across sequences with G and C"
        )

    st.divider()

    result_tabs = st.tabs([
        "Individual Analysis",
        "Nucleotide Composition",
        "GC Distribution",
        "GC Skew",
        "Sequence Comparison",
        "Coding Sequence Analysis",
        "Statistical Summary",
        "Export Results"
    ])


    # --------------------------------------------------------
    # TAB 1: INDIVIDUAL ANALYSIS
    # --------------------------------------------------------

    with result_tabs[0]:

        section_title("Individual Sequence Results")

        selected_id = st.selectbox(
            "Select sequence",
            options=[
                result["Sequence ID"]
                for result in results
            ]
        )

        selected = next(
            result for result in results
            if result["Sequence ID"] == selected_id
        )

        c1, c2, c3, c4 = st.columns(4)

        with c1:
            metric_card(
                "GC Content",
                f"{selected['GC Content (%)']:.2f}%",
                "Guanine + Cytosine"
            )

        with c2:
            metric_card(
                "AT Content",
                f"{selected['AT Content (%)']:.2f}%",
                "Adenine + Thymine/Uracil"
            )

        with c3:
            metric_card(
                "Sequence Length",
                f"{selected['Length']:,}",
                "Nucleotides"
            )

        with c4:
            metric_card(
                "GC Skew",
                format_number(selected["GC Skew"], 4),
                "(G-C)/(G+C)"
            )

        st.markdown("")

        left, right = st.columns(2)

        with left:

            st.plotly_chart(
                composition_chart(selected),
                use_container_width=True,
                key="individual_composition_chart"
            )

        with right:

            composition_table = pd.DataFrame({
                "Nucleotide": list(
                    selected["Composition"].keys()
                ),
                "Count": list(
                    selected["Composition"].values()
                ),
                "Percentage (%)": [
                    selected["Percentages"][base]
                    for base in selected["Composition"]
                ]
            })

            st.markdown("**Nucleotide Composition Details**")

            st.dataframe(
                composition_table.round(4),
                use_container_width=True,
                hide_index=True
            )

        st.markdown("")

        st.markdown("**Additional Sequence Statistics**")

        additional = pd.DataFrame({
            "Parameter": [
                "Sequence Type",
                "Canonical Nucleotides",
                "Ambiguous Nucleotides",
                "GC Count",
                "AT Count",
                "GC/AT Ratio",
                "AT Skew",
                "GC Classification"
            ],
            "Value": [
                selected["Sequence Type"],
                selected["Canonical Bases"],
                selected["Ambiguous Bases"],
                selected["GC Count"],
                selected["AT Count"],
                format_number(selected["GC/AT Ratio"], 4),
                format_number(selected["AT Skew"], 4),
                selected["GC Classification"]
            ]
        })

        st.dataframe(
            additional,
            use_container_width=True,
            hide_index=True
        )

        if selected["Ambiguous Bases"] > 0:

            st.warning(
                f"{selected['Ambiguous Bases']} ambiguous nucleotide(s) "
                "were excluded from GC and AT percentage denominators."
            )


    # --------------------------------------------------------
    # TAB 2: NUCLEOTIDE COMPOSITION
    # --------------------------------------------------------

    with result_tabs[1]:

        section_title("Nucleotide Composition Analysis")

        st.plotly_chart(
            composition_chart(first_result),
            use_container_width=True,
            key="overview_composition_chart"
        )

        st.caption(
            "The composition chart displays nucleotide counts. "
            "Ambiguous bases are reported separately."
        )

        st.markdown("**Composition Across All Sequences**")

        composition_df = pd.DataFrame([
            {
                "Sequence ID": result["Sequence ID"],
                "A": result["A"],
                "T": result["T"],
                "U": result["U"],
                "G": result["G"],
                "C": result["C"],
                "Ambiguous": result["Ambiguous Bases"]
            }
            for result in results
        ])

        st.dataframe(
            composition_df,
            use_container_width=True,
            hide_index=True
        )


    # --------------------------------------------------------
    # TAB 3: GC DISTRIBUTION
    # --------------------------------------------------------

    with result_tabs[2]:

        section_title("Sliding Window GC Analysis")

        selected_id = st.selectbox(
            "Choose sequence for GC distribution",
            options=[r["Sequence ID"] for r in results],
            key="window_sequence"
        )

        selected = next(
            r for r in results
            if r["Sequence ID"] == selected_id
        )

        if window_size > selected["Length"]:

            st.warning(
                "Window size exceeds sequence length. "
                "Choose a smaller window."
            )

        else:

            window_df = sliding_window_analysis(
                selected["Sequence"],
                int(window_size),
                int(step_size)
            )

            st.plotly_chart(
                gc_distribution_chart(window_df),
                use_container_width=True,
                key="gc_distribution_chart"
            )

            valid_windows = window_df[
                window_df["GC Content (%)"].notna()
            ]

            if not valid_windows.empty:

                c1, c2, c3 = st.columns(3)

                with c1:
                    metric_card(
                        "Mean Window GC",
                        f"{valid_windows['GC Content (%)'].mean():.2f}%",
                        "Average GC across valid windows"
                    )

                with c2:
                    metric_card(
                        "Maximum Window GC",
                        f"{valid_windows['GC Content (%)'].max():.2f}%",
                        "Highest local GC content"
                    )

                with c3:
                    metric_card(
                        "Minimum Window GC",
                        f"{valid_windows['GC Content (%)'].min():.2f}%",
                        "Lowest local GC content"
                    )

            st.markdown("**Sliding Window Results**")

            st.dataframe(
                window_df.round(4),
                use_container_width=True,
                hide_index=True
            )

            st.download_button(
                "Download Sliding Window CSV",
                data=create_csv(window_df),
                file_name=f"{selected_id}_GC_distribution.csv",
                mime="text/csv"
            )

            if window_df["GC Content (%)"].isna().any():

                st.caption(
                    "Windows without canonical nucleotides have undefined "
                    "GC content and are excluded from window summaries."
                )


    # --------------------------------------------------------
    # TAB 4: GC SKEW
    # --------------------------------------------------------

    with result_tabs[3]:

        section_title("GC Skew Analysis")

        selected_id = st.selectbox(
            "Choose sequence for GC skew",
            options=[r["Sequence ID"] for r in results],
            key="skew_sequence"
        )

        selected = next(
            r for r in results
            if r["Sequence ID"] == selected_id
        )

        skew_df = sliding_window_analysis(
            selected["Sequence"],
            min(int(window_size), selected["Length"]),
            int(step_size)
        )

        st.plotly_chart(
            gc_skew_chart(skew_df),
            use_container_width=True,
            key="gc_skew_chart"
        )

        st.markdown("**Cumulative GC Skew**")

        cumulative_df = cumulative_gc_skew(
            selected["Sequence"]
        )

        st.plotly_chart(
            cumulative_skew_chart(cumulative_df),
            use_container_width=True,
            key="cumulative_gc_skew_chart"
        )

        st.caption(
            "GC skew reflects strand-specific G/C asymmetry. "
            "It may provide useful comparative information, but "
            "its patterns alone do not establish replication origins."
        )

        with st.expander("View cumulative GC skew values"):

            st.dataframe(
                cumulative_df,
                use_container_width=True,
                hide_index=True
            )

        st.download_button(
            "Download Cumulative GC Skew CSV",
            data=create_csv(cumulative_df),
            file_name=f"{selected_id}_cumulative_GC_skew.csv",
            mime="text/csv"
        )


    # --------------------------------------------------------
    # TAB 5: SEQUENCE COMPARISON
    # --------------------------------------------------------

    with result_tabs[4]:

        section_title("GC Content Comparison")

        st.plotly_chart(
            comparison_chart(results_df),
            use_container_width=True,
            key="sequence_comparison_chart"
        )

        comparison_table = results_df[
            [
                "Source File",
                "Original Sequence ID",
                "Sequence ID",
                "Sequence Type",
                "Length",
                "GC Content (%)",
                "AT Content (%)",
                "GC Skew",
                "GC Classification"
            ]
        ]

        st.dataframe(
            comparison_table.round(4),
            use_container_width=True,
            hide_index=True
        )

        st.markdown("**GC Content Statistical Comparison**")

        if len(results) > 1:

            gc_values = results_df["GC Content (%)"]

            stats = pd.DataFrame({
                "Statistic": [
                    "Mean",
                    "Median",
                    "Standard Deviation",
                    "Minimum",
                    "Maximum",
                    "Range"
                ],
                "GC Content (%)": [
                    gc_values.mean(),
                    gc_values.median(),
                    gc_values.std(ddof=1) if len(gc_values) > 1 else np.nan,
                    gc_values.min(),
                    gc_values.max(),
                    gc_values.max() - gc_values.min()
                ]
            })

            st.dataframe(
                stats.round(4),
                use_container_width=True,
                hide_index=True
            )

            st.info(
                "The standard deviation describes variation among "
                "the submitted sequences. It is not a statistical "
                "test of evolutionary or biological significance."
            )

        else:

            st.info(
                "Upload multiple sequences to compare GC content "
                "between different genomes or organisms."
            )


    # --------------------------------------------------------
    # TAB 6: CODING SEQUENCE ANALYSIS
    # --------------------------------------------------------

    with result_tabs[5]:

        section_title("Codon Position GC Analysis")

        st.markdown("""
        Analyze GC content at the first, second and third nucleotide
        positions of coding codons (GC1, GC2 and GC3).
        """)

        selected_id = st.selectbox(
            "Select coding sequence",
            options=[r["Sequence ID"] for r in results],
            key="codon_sequence"
        )

        selected = next(
            r for r in results
            if r["Sequence ID"] == selected_id
        )

        st.warning(
            "Only select a sequence that represents a correctly "
            "oriented, in-frame coding sequence (CDS). "
            "This analysis does not automatically identify or verify ORFs."
        )

        if st.button(
            "Calculate GC1, GC2 and GC3",
            key="codon_calculate"
        ):

            try:

                codon_results = calculate_codon_gc(
                    selected["Sequence"]
                )

                st.session_state["codon_results"] = codon_results
                st.session_state["codon_sequence_id"] = selected_id

            except Exception as error:

                st.error(str(error))

        if (
            "codon_results" in st.session_state
            and st.session_state["codon_sequence_id"] == selected_id
        ):

            codon_results = st.session_state["codon_results"]

            c1, c2, c3 = st.columns(3)

            with c1:
                metric_card(
                    "GC1",
                    f"{codon_results['GC1 (%)']:.2f}%",
                    "First codon position"
                )

            with c2:
                metric_card(
                    "GC2",
                    f"{codon_results['GC2 (%)']:.2f}%",
                    "Second codon position"
                )

            with c3:
                metric_card(
                    "GC3",
                    f"{codon_results['GC3 (%)']:.2f}%",
                    "Third codon position"
                )

            st.plotly_chart(
                codon_position_chart(codon_results),
                use_container_width=True,
                key="codon_position_chart"
            )

            st.caption(
                f"Valid codons: {codon_results['Valid Codons']:,} | "
                f"Excluded ambiguous codons: "
                f"{codon_results['Excluded Codons']:,}"
            )

            codon_df = pd.DataFrame([codon_results])

            st.download_button(
                "Download Codon GC Results",
                data=create_csv(codon_df),
                file_name=f"{selected_id}_codon_GC.csv",
                mime="text/csv"
            )


    # --------------------------------------------------------
    # TAB 7: STATISTICAL SUMMARY
    # --------------------------------------------------------

    with result_tabs[6]:

        section_title("Statistical Summary")

        numerical_columns = [
            "Length",
            "GC Content (%)",
            "AT Content (%)",
            "GC Skew",
            "GC/AT Ratio"
        ]

        descriptive_stats = results_df[
            numerical_columns
        ].describe().T.reset_index()

        descriptive_stats = descriptive_stats.rename(
            columns={"index": "Parameter"}
        )

        st.dataframe(
            descriptive_stats.round(4),
            use_container_width=True,
            hide_index=True
        )

        st.markdown("**GC Classification Distribution**")

        classification_counts = (
            results_df["GC Classification"]
            .value_counts()
            .rename_axis("Classification")
            .reset_index(name="Sequence Count")
        )

        fig = px.pie(
            classification_counts,
            names="Classification",
            values="Sequence Count",
            hole=0.55,
            title="Distribution of GC Classifications",
            color="Classification",
            color_discrete_map={
                "Low GC": "#EA580C",
                "Intermediate GC": "#2563EB",
                "High GC": "#16A34A"
            }
        )

        fig.update_layout(
            height=380,
            paper_bgcolor="white"
        )

        st.plotly_chart(
            fig,
            use_container_width=True,
            key="gc_classification_chart"
        )

        st.caption(
            "GC classification is based on the thresholds "
            "selected in the sidebar. These categories are "
            "descriptive, not universal biological standards."
        )


    # --------------------------------------------------------
    # TAB 8: EXPORT
    # --------------------------------------------------------

    with result_tabs[7]:

        section_title("Export Analysis Results")

        st.markdown(
            "Download the calculated results for further analysis, "
            "documentation, or scientific reporting."
        )

        window_export = pd.DataFrame()

        if len(sequences) == 1:

            sequence = sequences[0]["sequence"]

            if len(sequence) >= window_size:

                window_export = sliding_window_analysis(
                    sequence,
                    int(window_size),
                    int(step_size)
                )

        codon_export = pd.DataFrame()

        if "codon_results" in st.session_state:

            codon_export = pd.DataFrame([
                st.session_state["codon_results"]
            ])

        col1, col2 = st.columns(2)

        with col1:

            st.download_button(
                "Download CSV Summary",
                data=create_csv(results_df),
                file_name="GC_Content_Summary.csv",
                mime="text/csv",
                use_container_width=True
            )

            st.download_button(
                "Download Excel Report",
                data=create_excel(
                    results_df,
                    window_export,
                    codon_export
                ),
                file_name="GC_Content_Analysis.xlsx",
                mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                use_container_width=True
            )

        with col2:

            st.download_button(
                "Download JSON Report",
                data=create_json(results),
                file_name="GC_Content_Analysis.json",
                mime="application/json",
                use_container_width=True
            )

            st.download_button(
                "Download TXT Report",
                data=create_text_report(
                    results,
                    int(window_size),
                    int(step_size)
                ),
                file_name="GC_Content_Report.txt",
                mime="text/plain",
                use_container_width=True
            )

        st.divider()

        st.markdown("**Complete GC Summary Preview**")

        st.dataframe(
            results_df,
            use_container_width=True,
            hide_index=True
        )


# ============================================================
# 12. FOOTER
# ============================================================

st.divider()

st.markdown(
    """
    <div style="text-align:center; color:#64748B; font-size:0.8rem;">
        GC Content Analyzer | Scientific Nucleotide Composition Analysis
        <br>
        Results are calculated directly from the submitted sequences.
    </div>
    """,
    unsafe_allow_html=True
)