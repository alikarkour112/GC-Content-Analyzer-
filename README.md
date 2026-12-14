# GC Content Analyzer

**A Bioinformatics Tool for Nucleotide Composition, GC Content, GC Skew, and Sequence Analysis**

The **GC Content Analyzer** is a Python-based bioinformatics application developed using Streamlit. It provides an interactive platform for analyzing DNA and RNA sequences, calculating nucleotide composition, evaluating GC content, and exploring GC distribution across genomic regions.

The application supports uploading multiple FASTA and GenBank files simultaneously, enabling researchers and students to analyze and compare multiple nucleotide sequences efficiently.

---

## Key Features

### 1. Multiple Sequence Upload
- Upload multiple FASTA or GenBank files simultaneously.
- Analyze multiple sequences within each uploaded file.
- Automatically identify DNA and RNA sequences.
- Validate nucleotide symbols using IUPAC nucleotide codes.
- Track the original filename and sequence ID for each record.
- Continue processing valid files if another uploaded file contains an error.

### 2. Nucleotide Composition Analysis
Calculate the frequency and percentage of individual nucleotides:

- Adenine (A)
- Thymine (T)
- Uracil (U)
- Guanine (G)
- Cytosine (C)
- Ambiguous nucleotides

Visualize nucleotide composition through interactive charts and detailed statistical tables.

### 3. GC and AT Content Analysis
- Calculate GC content as the percentage of guanine and cytosine among canonical nucleotides.
- Calculate AT content as the percentage of adenine and thymine, or adenine and uracil in RNA.
- Determine GC/AT ratios.
- Classify sequences according to customizable GC content thresholds.

### 4. GC Skew Analysis
Evaluate nucleotide strand asymmetry through:

- GC skew calculation.
- Sliding-window GC skew visualization.
- Cumulative GC skew analysis.
- Interactive graphical representation of GC skew patterns.

### 5. Sliding Window GC Analysis
Investigate regional GC variation throughout a nucleotide sequence.

Users can customize:
- Window size.
- Step size.

The application calculates GC content and GC skew for each window and generates interactive distribution plots.

### 6. GC1, GC2, and GC3 Analysis
Evaluate GC content at the three nucleotide positions of coding codons:

- **GC1:** GC content at the first codon position.
- **GC2:** GC content at the second codon position.
- **GC3:** GC content at the third codon position.

The analysis uses complete, unambiguous codons and requires a correctly oriented, in-frame DNA coding sequence.

### 7. Multiple Sequence Comparison
Compare nucleotide composition and GC-related characteristics across multiple sequences.

The comparison includes:
- Sequence length.
- GC content.
- AT content.
- GC skew.
- GC classification.
- Descriptive statistical summaries.

### 8. Interactive Visualizations
The application provides interactive Plotly visualizations, including:

- Nucleotide composition charts.
- GC content distribution plots.
- GC skew plots.
- Cumulative GC skew plots.
- GC content comparison charts.
- GC1, GC2, and GC3 visualizations.

### 9. Data Export
Export analysis results in several formats:

| Format | Exported Data |
|---|---|
| CSV | GC summary and individual analysis tables |
| Excel | GC summary, available sliding-window results, and coding-sequence results |
| JSON | Detailed sequence analysis results |
| TXT | Formatted scientific analysis report |

---

## Scientific Analysis Parameters

| Parameter | Description |
|---|---|
| GC Content | Percentage of guanine and cytosine nucleotides |
| AT Content | Percentage of adenine and thymine/uracil nucleotides |
| GC Skew | Measure of guanine and cytosine strand asymmetry |
| AT Skew | Measure of adenine and thymine/uracil asymmetry |
| GC/AT Ratio | Comparison of GC and AT nucleotide abundance |
| GC1 | GC content at the first codon position |
| GC2 | GC content at the second codon position |
| GC3 | GC content at the third codon position |
| Cumulative GC Skew | Running assessment of GC asymmetry along a sequence |

Ambiguous nucleotides are excluded from GC and AT percentage denominators.

---

## Supported File Formats

| Format | Extension | Description |
|---|---|---|
| FASTA | `.fasta` | Nucleotide sequence files |
| FASTA | `.fa` | FASTA sequence files |
| FASTA | `.fas` | FASTA sequence files |
| FASTA | `.fna` | Nucleotide FASTA files |
| FASTA | `.ffn` | FASTA nucleotide records |
| GenBank | `.gb` | GenBank sequence files |
| GenBank | `.gbk` | GenBank sequence files |
| GenBank | `.genbank` | GenBank sequence files |

The application also supports manually pasted nucleotide sequences and multi-record FASTA text.

---

## Installation

### 1. Clone the Repository

```bash
git clone https://github.com/YOUR-USERNAME/gc-content-analyzer.git
```

Navigate to the project directory:

```bash
cd gc-content-analyzer
```

### 2. Create a Virtual Environment (Recommended)

```bash
python -m venv venv
```

Activate it on Windows:

```powershell
.\venv\Scripts\Activate.ps1
```

Activate it on macOS or Linux:

```bash
source venv/bin/activate
```

### 3. Install Dependencies

```bash
python -m pip install -r requirements.txt
```

### 4. Run the Application

```bash
python -m streamlit run app.py
```

The application will open in your default browser.

---

## Dependencies

| Library | Purpose |
|---|---|
| Streamlit | Interactive web application |
| Biopython | Biological sequence parsing and validation |
| Pandas | Data processing and tabular analysis |
| NumPy | Numerical calculations |
| Plotly | Interactive scientific visualizations |
| OpenPyXL | Excel report generation |

### requirements.txt

```text
streamlit
biopython
pandas
numpy
plotly
openpyxl
```

---

## How to Use

1. Launch the application.
2. Select **Upload Biological File** or **Paste Sequence**.
3. Upload one or multiple FASTA/GenBank files.
4. Review the detected sequences and their source filenames.
5. Configure GC classification thresholds in the sidebar.
6. Set the sliding-window size and step size.
7. Click **Run GC Content Analysis**.
8. Explore the individual analysis, nucleotide composition, GC distribution, GC skew, sequence comparison, and coding-sequence analysis tabs.
9. Export your results in the required format.

---

## Potential Applications

This tool can support several bioinformatics and molecular biology applications:

- Genome nucleotide composition analysis.
- Comparative GC content analysis between genomic sequences.
- Regional GC variation investigation.
- Nucleotide strand asymmetry analysis.
- Coding-sequence GC positional analysis.
- Preliminary comparative analysis of viral and microbial genomes.
- Educational demonstrations of genome composition and sequence characteristics.

---

## Limitations and Scientific Considerations

- GC content alone cannot establish evolutionary relationships, pathogenicity, or host adaptation.
- GC skew patterns do not independently confirm replication origins.
- GC1, GC2, and GC3 analysis requires a correctly oriented, in-frame coding DNA sequence.
- Ambiguous nucleotides are excluded from GC and AT percentage denominators.
- The application performs sequence composition analysis; it does not perform genome annotation, phylogenetic reconstruction, or functional prediction.

---

## Technology Stack

- **Programming Language:** Python
- **Application Framework:** Streamlit
- **Bioinformatics Library:** Biopython
- **Data Analysis:** Pandas and NumPy
- **Visualization:** Plotly
- **Report Generation:** OpenPyXL

---

## License

This project is licensed under the MIT License.

---

**GC Content Analyzer | Bioinformatics Toolkit**

Developed to facilitate accessible and interactive nucleotide composition analysis.