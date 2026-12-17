#!/usr/bin/env python3
"""Zero-dependency CLI & library for analytical peptide reconstitution & molarity calculations.

Supports nominal vs. quantitative measured vial mass, net peptide content adjustment,
and multi-component blend per-analyte concentration splits for laboratory R&D workflows.
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import asdict, dataclass

PRESETS_MW: dict[str, dict[str, str | float]] = {
    "tirzepatide": {"cas": "2023788-19-2", "mw": 4813.52},
    "semaglutide": {"cas": "910463-68-2", "mw": 4113.58},
    "retatrutide": {"cas": "2381037-37-3", "mw": 4731.33},
    "bpc-157": {"cas": "137525-51-0", "mw": 1419.54},
    "tb-500": {"cas": "77591-33-4", "mw": 4963.50},
}


@dataclass(frozen=True)
class ReconstitutionResult:
    effective_peptide_mg: float
    diluent_ml: float
    concentration_mg_per_ml: float
    concentration_mcg_per_ml: float
    molarity_um: float | None
    target_aliquot_mcg: float | None
    draw_volume_ml: float | None
    u100_units: float | None
    u50_units: float | None
    u30_units: float | None


def calculate_reconstitution(
    vial_mg: float,
    diluent_ml: float,
    mw: float | None = None,
    net_peptide_pct: float = 100.0,
    target_mcg: float | None = None,
) -> ReconstitutionResult:
    """Compute mass/volume, molarity (uM), and syringe unit equivalence."""
    if vial_mg <= 0:
        raise ValueError("vial_mg must be > 0")
    if diluent_ml <= 0:
        raise ValueError("diluent_ml must be > 0")
    if not (0 < net_peptide_pct <= 100.0):
        raise ValueError("net_peptide_pct must be in (0, 100]")
    if mw is not None and mw <= 0:
        raise ValueError("mw must be > 0")

    effective_mg = vial_mg * (net_peptide_pct / 100.0)
    mg_per_ml = effective_mg / diluent_ml
    mcg_per_ml = mg_per_ml * 1000.0
    molarity_um = ((mg_per_ml / mw) * 1_000_000.0) if mw is not None else None

    draw_ml = (target_mcg / mcg_per_ml) if (target_mcg is not None and target_mcg > 0) else None
    units = (draw_ml * 100.0) if draw_ml is not None else None

    return ReconstitutionResult(
        effective_peptide_mg=round(effective_mg, 4),
        diluent_ml=round(diluent_ml, 4),
        concentration_mg_per_ml=round(mg_per_ml, 4),
        concentration_mcg_per_ml=round(mcg_per_ml, 2),
        molarity_um=round(molarity_um, 2) if molarity_um is not None else None,
        target_aliquot_mcg=target_mcg,
        draw_volume_ml=round(draw_ml, 4) if draw_ml is not None else None,
        u100_units=round(units, 2) if (units is not None and units <= 100.0) else round(units, 2) if units is not None else None,
        u50_units=round(units, 2) if (units is not None and units <= 50.0) else None,
        u30_units=round(units, 2) if (units is not None and units <= 30.0) else None,
    )


def split_blend_components(
    components: list[tuple[str, float, float | None]],
    diluent_ml: float,
    net_peptide_pct: float = 100.0,
) -> list[dict[str, float | str | None]]:
    """Compute per-analyte stock concentration for a co-lyophilized peptide blend."""
    rows: list[dict[str, float | str | None]] = []
    for name, share_mg, mw in components:
        res = calculate_reconstitution(
            vial_mg=share_mg,
            diluent_ml=diluent_ml,
            mw=mw,
            net_peptide_pct=net_peptide_pct,
        )
        rows.append(
            {
                "component": name,
                "nominal_share_mg": share_mg,
                "effective_mg": res.effective_peptide_mg,
                "concentration_mg_per_ml": res.concentration_mg_per_ml,
                "concentration_mcg_per_ml": res.concentration_mcg_per_ml,
                "molarity_um": res.molarity_um,
            }
        )
    return rows


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Analytical peptide reconstitution, net-peptide molarity, and blend concentration calculator."
    )
    p.add_argument("--preset", choices=sorted(PRESETS_MW.keys()), help="Optional built-in peptide MW preset")
    p.add_argument("--vial-mg", type=float, help="Nominal or quantitative measured mass in mg (e.g. 10 or 10.92)")
    p.add_argument("--diluent-ml", type=float, required=True, help="Diluent volume in mL")
    p.add_argument("--mw", type=float, help="Free-base peptide molecular weight (g/mol)")
    p.add_argument("--net-pct", type=float, default=100.0, help="Net peptide content percentage from COA (default: 100)")
    p.add_argument("--target-mcg", type=float, help="Optional target aliquot in mcg")
    p.add_argument(
        "--blend",
        action="append",
        metavar="NAME:MG[:MW]",
        help="Repeatable component specification for composite blends (e.g. BPC-157:5:1419.54)",
    )
    p.add_argument("--json", action="store_true", help="Emit JSON output")
    return p


def main(argv: list[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)

    if args.blend:
        comps: list[tuple[str, float, float | None]] = []
        for raw in args.blend:
            parts = raw.split(":")
            if len(parts) not in (2, 3):
                parser.error(f"Invalid --blend format {raw!r}; expected NAME:MG or NAME:MG:MW")
            name = parts[0].strip()
            mg = float(parts[1])
            mw = float(parts[2]) if len(parts) == 3 and parts[2].strip() else None
            comps.append((name, mg, mw))
        rows = split_blend_components(comps, diluent_ml=args.diluent_ml, net_peptide_pct=args.net_pct)
        if args.json:
            print(json.dumps(rows, indent=2))
        else:
            for row in rows:
                print(
                    f"{row['component']}: {row['effective_mg']} mg -> "
                    f"{row['concentration_mg_per_ml']} mg/mL ({row['concentration_mcg_per_ml']} mcg/mL)"
                    + (f" | {row['molarity_um']} uM" if row["molarity_um"] is not None else "")
                )
        return 0

    if args.vial_mg is None:
        parser.error("--vial-mg is required unless --blend is used")

    mw = args.mw
    if mw is None and args.preset:
        mw = float(PRESETS_MW[args.preset]["mw"])

    res = calculate_reconstitution(
        vial_mg=args.vial_mg,
        diluent_ml=args.diluent_ml,
        mw=mw,
        net_peptide_pct=args.net_pct,
        target_mcg=args.target_mcg,
    )
    if args.json:
        print(json.dumps(asdict(res), indent=2))
    else:
        print(f"Effective peptide: {res.effective_peptide_mg} mg in {res.diluent_ml} mL")
        print(f"Concentration:     {res.concentration_mg_per_ml} mg/mL ({res.concentration_mcg_per_ml} mcg/mL)")
        if res.molarity_um is not None:
            print(f"Molarity:          {res.molarity_um} uM")
        if res.draw_volume_ml is not None:
            print(f"Target aliquot:    {res.target_aliquot_mcg} mcg -> {res.draw_volume_ml} mL ({res.u100_units} U-100 units)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
