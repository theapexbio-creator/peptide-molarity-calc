# peptide-molarity-calc

Zero-dependency Python 3 utility for analytical peptide reconstitution, net-peptide mass-balance adjustment, molarity (`uM`), and multi-component blend concentration splits.

For laboratory research, HPLC calibration setup, and analytical reference workflows only. Not for clinical or human use.

## Quick Start

```bash
# Single peptide with free-base MW preset and net peptide content adjustment (90% from COA)
python3 peptide_molarity.py --preset tirzepatide --vial-mg 10 --diluent-ml 2 --net-pct 90 --target-mcg 2500

# Using quantitative measured vial mass (e.g. 10.92 mg from an independent HPLC report)
python3 peptide_molarity.py --preset bpc-157 --vial-mg 10.92 --diluent-ml 2 --target-mcg 250

# Co-lyophilized dual-peptide blend (split individual nominal masses rather than summing total cake)
python3 peptide_molarity.py --diluent-ml 2 --blend BPC-157:5:1419.54 --blend TB-500:5:4963.50 --json
```

## Run Unit Tests

```bash
python3 -m unittest discover -v
```

## Analytical Reference Documentation

- Interactive web calculator: https://theapexbio.com/peptide-calculator/
- Free base vs. acetate mass balance & net peptide content: https://theapexbio.com/knowledge-hub/tirzepatide-2023788-19-2-free-base-vs-acetate-coa-hplc/
- Multi-component blend RP-HPLC & mass splits: https://theapexbio.com/knowledge-hub/peptide-synergy-blends-multi-peak-hplc-coa-verification/
- Verifying third-party quantitative mg vs. purity %: https://theapexbio.com/knowledge-hub/how-to-read-janoshik-hplc-ms-report-verify-task-id/
