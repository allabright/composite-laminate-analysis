# Composite Laminate Analysis & Optimization

![Python Version](https://img.shields.io/badge/python-3.9+-blue.svg)
![License](https://img.shields.io/badge/license-MIT-green.svg)

## Overview

This project provides a Python-based tool for the thermo-mechanical analysis and design optimization of composite pressure vessels using Classical Laminate Theory. The analysis is performed within a Jupyter Notebook, which serves as a detailed report of the methodology and results.

The primary goals of this project are:
- Analyze the residual thermal strains and stresses in a baseline composite laminate.
- Conduct a static strength analysis to determine the burst pressure of a vessel, using both Hashin and Tsai-Hill failure criteria.
- Perform a design optimization to find a laminate stacking sequence that maximizes the burst pressure.

Note that this code was developed for a university assignment, and so is not in a production-ready state. For example, the optimization steps take around twenty minutes to run.

---

## Getting Started

Follow these instructions to set up the environment and run the analysis on your local machine.

### Prerequisites

- Python 3.9 or higher
- `pip` (Python package installer)

### Installation

1.  **Clone the repository:**
    ```bash
    git clone https://github.com/allabright/composite-laminate-analysis
    cd https://github.com/allabright/composite-laminate-analysis
    ```

2.  **Create and activate a virtual environment (recommended):**
    ```bash
    # For macOS/Linux
    python3 -m venv venv
    source venv/bin/activate

    # For Windows
    python -m venv venv
    .\venv\Scripts\activate
    ```

3.  **Install the required dependencies:**
    ```bash
    pip install -r requirements.txt
    ```
