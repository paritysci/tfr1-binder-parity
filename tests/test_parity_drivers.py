"""Smoke tests for the Parity Compute MCP + parity-cli driver migration (Core Option B)."""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"
TARGET_PDB = REPO / "data/targets/tfr1_apical_189_383.pdb"
TARGET_SEQ = REPO / "data/targets/apical_domain_189_383.seq"

REWRITTEN_CORE_DRIVERS = [
    "scripts/_parity_driver.py",
    "scripts/gen_boltzgen.sh",
    "scripts/gen_rfd1.sh",
    "scripts/gen_genie3_tfr1.sh",
    "scripts/mpnn_rfd.py",
    "scripts/run_boltz.sh",
    "scripts/run_chai.sh",
    "scripts/chai_fold_adapt.py",
    "scripts/run_protenix_tfr1.sh",
    "scripts/fold_protenix_tfr1.py",
    "scripts/fold_af2ig.sh",
    "scripts/af2ig_sharded.sh",
    "scripts/esmfold_monomer.py",
    "scripts/propka_switch.py",
    "scripts/openmm_two_state_switch.py",
    "scripts/novelty_struct.py",
    "scripts/fold_diversity.py",
    "scripts/install_switch.sh",
    "scripts/run_autonomous_loop.py",
]


def test_mcp_config_points_to_parity_endpoint() -> None:
    mcp_path = REPO / ".mcp.json"
    assert mcp_path.is_file()
    cfg = json.loads(mcp_path.read_text(encoding="utf-8"))
    assert cfg["mcpServers"]["parity"]["url"] == "https://mcp.paritysci.com"
    assert cfg["mcpServers"]["parity"]["type"] == "http"


def test_core_drivers_have_no_hardcoded_local_gpu_paths() -> None:
    forbidden = ["/home/prachh", "CUDA_VISIBLE_DEVICES", "third_party/boltzgen", ".venv-boltz", ".venv-chai", "tools/foldseek/bin/foldseek"]
    for rel in REWRITTEN_CORE_DRIVERS:
        text = (REPO / rel).read_text(encoding="utf-8")
        for token in forbidden:
            assert token not in text, f"{rel} still contains obsolete local GPU token: {token}"


def test_python_and_shell_drivers_dry_run_valid_payloads(tmp_path: Path) -> None:
    env = {**os.environ, "DRY_RUN": "1"}
    seq_csv = tmp_path / "seqs.csv"
    seq_csv.write_text("name,sequence\ncand_1,MKTAYIAKQRQISFVKSHFSRQ\n", encoding="utf-8")
    tsv = tmp_path / "pairs.tsv"
    tsv.write_text(f"tfr1_test\t{TARGET_PDB}\n", encoding="utf-8")
    pdbdir = tmp_path / "pdbs"
    pdbdir.mkdir()
    (pdbdir / "des_0.pdb").write_text(TARGET_PDB.read_text(encoding="utf-8"), encoding="utf-8")

    # openmm_two_state_switch.py dry-run
    r_omm = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "openmm_two_state_switch.py"),
            str(TARGET_PDB),
            "--target-chains",
            "A",
            "--binder-chains",
            "B",
            "--relax",
            "--dry-run",
        ],
        capture_output=True,
        text=True,
        check=True,
        env=env,
    )
    assert '"model": "openmm-relax"' in r_omm.stdout
    assert '"model": "openmm-two-state-mmgbsa"' in r_omm.stdout

    # propka_switch.py dry-run
    r_pk = subprocess.run(
        [sys.executable, str(SCRIPTS / "propka_switch.py"), str(tsv), str(tmp_path / "pka.tsv"), "--dry-run"],
        capture_output=True,
        text=True,
        check=True,
        env=env,
    )
    assert '"model": "propka3"' in r_pk.stdout

    # esmfold_monomer.py dry-run uses canonical StructureFoldInputSchema (chains[])
    r_esm = subprocess.run(
        [sys.executable, str(SCRIPTS / "esmfold_monomer.py"), str(seq_csv), str(tmp_path / "esm"), "--dry-run"],
        capture_output=True,
        text=True,
        check=True,
        env=env,
    )
    assert '"model": "esmfold-v1"' in r_esm.stdout
    assert '"chains"' in r_esm.stdout

    # mpnn_rfd.py dry-run
    r_mpnn = subprocess.run(
        [sys.executable, str(SCRIPTS / "mpnn_rfd.py"), "--pdbdir", str(pdbdir), "--out", str(tmp_path / "out.csv"), "--dry-run"],
        capture_output=True,
        text=True,
        check=True,
        env=env,
    )
    assert '"model": "ligandmpnn"' in r_mpnn.stdout
    assert '"omit_aa": "C"' in r_mpnn.stdout

    # chai_fold_adapt.py dry-run uses msa: empty on binder chain A
    r_chai = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "chai_fold_adapt.py"),
            str(seq_csv),
            str(TARGET_SEQ),
            str(tmp_path / "chai"),
            "--seeds",
            "0",
            "--dry-run",
        ],
        capture_output=True,
        text=True,
        check=True,
        env=env,
    )
    assert '"model": "chai-1"' in r_chai.stdout
    assert '"msa": "empty"' in r_chai.stdout

    # fold_protenix_tfr1.py dry-run
    r_prot = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "fold_protenix_tfr1.py"),
            "--seqs",
            str(seq_csv),
            "--species",
            "human",
            "--out",
            str(tmp_path / "prot"),
            "--dry-run",
        ],
        capture_output=True,
        text=True,
        check=True,
        env=env,
    )
    assert '"model": "protenix-v1"' in r_prot.stdout

    # bash wrappers parse cleanly under bash -n
    for sh in [
        "gen_boltzgen.sh",
        "gen_rfd1.sh",
        "gen_genie3_tfr1.sh",
        "run_boltz.sh",
        "run_chai.sh",
        "run_protenix_tfr1.sh",
        "fold_af2ig.sh",
        "af2ig_sharded.sh",
        "install_switch.sh",
    ]:
        subprocess.run(["bash", "-n", str(SCRIPTS / sh)], check=True)


def test_gemmi_scipy_and_loop_dry_run(tmp_path: Path) -> None:
    import gemmi  # noqa: F401
    import scipy  # noqa: F401

    seq_csv = tmp_path / "seqs.csv"
    seq_csv.write_text("name,sequence\ncand_1,MKTAYIAKQRQISFVKSHFSRQ\n", encoding="utf-8")
    env = {**os.environ, "DRY_RUN": "1"}

    r_nov = subprocess.run(
        [sys.executable, str(SCRIPTS / "novelty_struct.py"), "--seqs", str(seq_csv), "--out", str(tmp_path / "nov.csv"), "--struct-dir", str(tmp_path / "esm"), "--dry-run"],
        capture_output=True,
        text=True,
        check=True,
        env=env,
    )
    assert '"model": "foldseek"' in r_nov.stdout

    r_loop = subprocess.run(
        [sys.executable, str(SCRIPTS / "run_autonomous_loop.py"), "--out-dir", str(tmp_path / "loop"), "--max-rounds", "1", "--dry-run"],
        capture_output=True,
        text=True,
        check=True,
        env=env,
    )
    assert "dry-run validated pipeline stages cleanly" in r_loop.stdout
