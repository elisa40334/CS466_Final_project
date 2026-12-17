# CS466_Final_project
# Pairwise Sequence Alignment Project

## Overview

This project investigates how different pairwise sequence alignment algorithms and scoring parameters affect alignment accuracy under simulated evolutionary conditions.

The experiments compare alignment methods, gap penalty models, and scoring configurations using simulated DNA sequence data.

## Research Objectives

- Compare Smith–Waterman and Needleman–Wunsch algorithms.
- Evaluate linear and affine gap penalty models.
- Investigate the effects of different scoring parameters.
- Validate the best-performing scoring configuration using independent data.

## Experiments

### 1. Smith–Waterman vs. Needleman–Wunsch

Compare local and global sequence alignment algorithms to evaluate their alignment accuracy.

### 2. Linear Gap vs. Affine Gap

Compare linear and affine gap penalty models to investigate how gap costs affect alignment performance.

### 3. Scoring Parameter Comparison

Evaluate different combinations of:
- Match scores
- Mismatch penalties
- Gap opening penalties
- Gap extension penalties

### 4. Independent Validation

Test the selected scoring configuration on an independent set of simulated sequences to evaluate whether the observed improvement is reproducible.

## Evaluation Metrics

The alignment results are evaluated using:

- **Precision:** The proportion of predicted aligned residue pairs that are correct.
- **Recall:** The proportion of reference aligned residue pairs recovered by the predicted alignment.
- **F1-score:** The harmonic mean of precision and recall.

## Project Structure

```text
SequenceAlignmentProject/
│
├── data/           # Simulated sequence datasets
│
├── results/        # Experimental results, CSV files, and figures
│
├── src/            # Python source code
│   └── alignment/  # Sequence alignment implementations
│
├── README.md       # Project documentation
└── .gitignore      # Files excluded from Git
```

## Technologies

- Python 3.13
- Biopython
- NumPy
- pandas
- Matplotlib
- SciPy
- Git and GitHub

## Installation

Clone the repository:

```bash
git clone https://github.com/elisa40334/CS466_Final_project.git
cd CS466_Final_project
```

Install the required packages:

```bash
pip install biopython numpy pandas matplotlib scipy
```

## Running the Experiments

Experiment scripts are located in the `src/` directory.

For example:

```bash
python src/compare_algorithms_jc.py
```

Other experiment scripts include:

- `compare_linear_affine_jc.py`
- `compare_scoring_parameters.py`
- `independent_validation_statistics.py`
- `validate_best_parameters.py`

Generated results are saved in the `results/` directory.

## Dataset

The simulated sequence data are based on the Rosenberg Lab Pairwise Alignment Simulations Dataset.

**Reference:**

Rosenberg, M. S. (2005). Evolutionary distance estimation and fidelity of pair wise sequence alignment. *BMC Bioinformatics*, 6, 102.

https://doi.org/10.1186/1471-2105-6-102

Dataset source: https://www.rosenberglab.net/data.html
