from __future__ import annotations

import json
import math
import runpy
import sys
from pathlib import Path
from typing import List

import pytest

from molpacd.cli import main
from molpacd.io import read_structure, write_structure
from molpacd.models import AtomRecord, StructureData

FIXTURE = Path(__file__).parent / "data" / "2iww.pdb"


def _cavity_lipid_fixture(path: Path) -> None:
    atoms: List[AtomRecord] = []
    serial = 1
    for z in range(-15, 16, 5):
        for i in range(12):
            angle = 2 * math.pi * i / 12
            atoms.append(
                AtomRecord(
                    record="ATOM",
                    serial=serial,
                    name="CA",
                    resname="ALA",
                    chain_id="P",
                    res_seq=serial,
                    x=8.0 * math.cos(angle),
                    y=8.0 * math.sin(angle),
                    z=float(z),
                )
            )
            serial += 1
    atoms.append(
        AtomRecord(
            record="ATOM",
            serial=9001,
            name="C1",
            resname="PC",
            chain_id="L",
            res_seq=1,
            x=0.0,
            y=0.0,
            z=0.0,
        )
    )
    atoms.append(
        AtomRecord(
            record="ATOM",
            serial=9002,
            name="C1",
            resname="PC",
            chain_id="L",
            res_seq=2,
            x=20.0,
            y=0.0,
            z=0.0,
        )
    )
    write_structure(StructureData(atoms=atoms, source_format="pdb"), path)


def test_cli_analyze_json(capsys: pytest.CaptureFixture[str]) -> None:
    assert main(["analyze", str(FIXTURE), "--axis", "z", "--json"]) == 0

    payload = json.loads(capsys.readouterr().out)
    assert payload["axis"] == [0.0, 0.0, 1.0]
    assert payload["negative"]["atom_count"] >= 12
    assert payload["positive"]["atom_count"] >= 12


def test_cli_analyze_text(capsys: pytest.CaptureFixture[str]) -> None:
    assert main(["analyze", str(FIXTURE), "--axis", "z"]) == 0

    output = capsys.readouterr().out
    assert "axis: (0.000, 0.000, 1.000)" in output
    assert "negative: atoms=" in output
    assert "positive: atoms=" in output


def test_cli_add_text_dry_run(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    capped = tmp_path / "capped.pdb"

    assert (
        main(
            [
                "add",
                str(FIXTURE),
                "-o",
                str(capped),
                "--axis",
                "z",
                "--seed",
                "9",
                "--dry-run",
            ]
        )
        == 0
    )

    output = capsys.readouterr().out
    assert "total added atoms" in output
    assert "wrote" not in output
    assert not capped.exists()


def test_cli_add_json_and_remove_outputs(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    capped = tmp_path / "capped.pdb"
    decapped_text = tmp_path / "decapped-text.pdb"
    decapped_json = tmp_path / "decapped-json.pdb"

    assert (
        main(
            [
                "add",
                str(FIXTURE),
                "-o",
                str(capped),
                "--axis",
                "z",
                "--seed",
                "9",
                "--json",
            ]
        )
        == 0
    )
    add_payload = json.loads(capsys.readouterr().out)
    assert add_payload["added_count"] > 0
    assert add_payload["wrote"] == str(capped)
    assert capped.exists()

    assert main(["remove", str(capped), "-o", str(decapped_text)]) == 0
    remove_text = capsys.readouterr().out
    assert "removed " in remove_text
    assert "wrote" in remove_text
    assert decapped_text.exists()

    assert main(["remove", str(capped), "-o", str(decapped_json), "--json"]) == 0
    remove_payload = json.loads(capsys.readouterr().out)
    assert remove_payload["removed_count"] == add_payload["added_count"]
    assert remove_payload["wrote"] == str(decapped_json)
    assert decapped_json.exists()


def test_cli_remove_lipids_text_and_json(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    fixture = tmp_path / "packed.pdb"
    _cavity_lipid_fixture(fixture)
    cleaned_text = tmp_path / "cleaned-text.pdb"
    cleaned_json = tmp_path / "cleaned-json.pdb"

    assert main(["remove-lipids", str(fixture), "-o", str(cleaned_text)]) == 0
    output = capsys.readouterr().out
    assert "removed 1 of 2 lipid residues" in output
    assert "wrote" in output
    assert cleaned_text.exists()

    assert main(["remove-lipids", str(fixture), "-o", str(cleaned_json), "--json"]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["total_lipid_residues"] == 2
    assert payload["removed_lipid_residues"] == 1
    assert payload["kept_lipid_residues"] == 1
    assert payload["wrote"] == str(cleaned_json)
    assert cleaned_json.exists()


def test_cli_remove_lipids_cavity_radius_and_margin_overrides(tmp_path: Path) -> None:
    fixture = tmp_path / "packed.pdb"
    _cavity_lipid_fixture(fixture)
    cleaned = tmp_path / "cleaned.pdb"

    assert (
        main(
            [
                "remove-lipids",
                str(fixture),
                "-o",
                str(cleaned),
                "--cavity-radius",
                "25",
                "--margin",
                "0",
                "--json",
            ]
        )
        == 0
    )


def test_cli_reports_errors_and_debug_reraises(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    missing = tmp_path / "missing.pdb"

    assert main(["analyze", str(missing)]) == 1
    assert "molpacd: error:" in capsys.readouterr().err

    with pytest.raises(FileNotFoundError):
        main(["--debug", "analyze", str(missing)])


def test_cli_version_and_module_entrypoint(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    with pytest.raises(SystemExit) as direct_exit:
        main(["--version"])
    assert direct_exit.value.code == 0
    assert "molpacd " in capsys.readouterr().out

    monkeypatch.setattr(sys, "argv", ["molpacd", "--version"])
    with pytest.raises(SystemExit) as module_exit:
        runpy.run_module("molpacd.__main__", run_name="__main__")
    assert module_exit.value.code == 0
    assert "molpacd " in capsys.readouterr().out


def _break_fixture(path: Path) -> None:
    """2IWW with a loop deleted: an unmodelled region, which is what tleap mis-bonds."""
    structure = read_structure(FIXTURE)
    kept = [atom for atom in structure.atoms if not 40 <= atom.res_seq <= 60]
    write_structure(structure.with_atoms(kept), path)


def _overlap_fixture(path: Path) -> None:
    rows = [
        (1, "POPC", "C14", 10.000, 10.000, 10.000),
        (1, "POPC", "H4S", 10.900, 10.000, 10.000),
        (2, "WAT", "O", 10.000, 10.000, 10.000),
        (2, "WAT", "H1", 10.960, 10.000, 10.000),
    ]
    lines = ["overlap fixture\n", f"{len(rows)}\n"]
    for serial, (res_seq, resname, name, x, y, z) in enumerate(rows, start=1):
        lines.append(
            f"{res_seq:>5}{resname:<5}{name:>5}{serial:>5}{x / 10:8.3f}{y / 10:8.3f}{z / 10:8.3f}\n"
        )
    lines.append("   4.00000   4.00000   4.00000\n")
    path.write_text("".join(lines))


def test_cli_find_breaks_reports_an_intact_structure(capsys: pytest.CaptureFixture[str]) -> None:
    assert main(["find-breaks", str(FIXTURE)]) == 0
    out = capsys.readouterr().out
    assert "no chain breaks found" in out
    assert "measured from" in out


def test_cli_find_breaks_reports_a_gap(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    source = tmp_path / "gap.pdb"
    _break_fixture(source)

    assert main(["find-breaks", str(source)]) == 0
    assert "chain A: ALA39 -> LYS61" in capsys.readouterr().out

    assert main(["find-breaks", str(source), "--json"]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert len(payload["breaks"]) == 1
    assert payload["breaks"][0]["after_res_seq"] == 61
    assert payload["geometry"]["source"] == "measured"


def test_cli_cap_breaks_writes_caps(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    source = tmp_path / "gap.pdb"
    target = tmp_path / "capped.pdb"
    _break_fixture(source)

    assert main(["cap-breaks", str(source), "-o", str(target)]) == 0
    out = capsys.readouterr().out
    assert "with NME 40 and ACE 60" in out
    assert "added 5 atoms" in out

    resnames = {atom.resname for atom in read_structure(target).atoms}
    assert {"ACE", "NME"} <= resnames
    # Capping again is a no-op rather than a second set of caps.
    assert main(["cap-breaks", str(target), "-o", str(tmp_path / "again.pdb")]) == 0
    assert "no chain breaks found" in capsys.readouterr().out


def test_cli_cap_breaks_json_and_fixed_phi(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    source = tmp_path / "gap.pdb"
    _break_fixture(source)

    assert (
        main(
            [
                "cap-breaks",
                str(source),
                "-o",
                str(tmp_path / "capped.pdb"),
                "--ace-phi",
                "-60",
                "--chain",
                "A",
                "--json",
            ]
        )
        == 0
    )
    payload = json.loads(capsys.readouterr().out)
    assert payload["added_count"] == 5
    assert payload["capped"][0]["ace_phi"] == -60.0


def test_cli_relieve_overlaps(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    source = tmp_path / "packed.gro"
    target = tmp_path / "relieved.gro"
    report = tmp_path / "report.txt"
    _overlap_fixture(source)

    assert main(["relieve-overlaps", str(source), "-o", str(target), "--report", str(report)]) == 0
    out = capsys.readouterr().out
    assert "pairs closer than 0.5 A in the input" in out
    assert "1POPC:C14(1) -- 2WAT:O(3)" in report.read_text()
    assert target.exists()

    assert main(["relieve-overlaps", str(source), "-o", str(target), "--json"]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["atom_count"] == 4
    assert payload["moved_atom_count"] >= 2


def test_cli_reports_bad_overlap_options(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    source = tmp_path / "packed.gro"
    _overlap_fixture(source)

    assert (
        main(
            [
                "relieve-overlaps",
                str(source),
                "-o",
                str(tmp_path / "out.gro"),
                "--min-distance",
                "2.0",
            ]
        )
        == 1
    )
    assert "at most 1.0 A" in capsys.readouterr().err
