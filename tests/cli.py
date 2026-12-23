"""Windows end-to-end CLI and worker checks. No network or Python packages."""
import argparse
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
EXE = ROOT / "XtalRefine.exe"
SAMPLE = ROOT / "examples" / "twin.ins"
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--gpu", action="store_true", help="also require native GPU execution")
args = parser.parse_args()
if not __debug__:
    raise RuntimeError("Run without -O so checks remain enabled.")


def call(*argv, rc=0, stdin="", hide_gpu=False):
    env = os.environ.copy()
    if hide_gpu:
        env["CUDA_VISIBLE_DEVICES"] = "-1"
    proc = subprocess.run([str(EXE), *map(str, argv)], input=stdin.encode("utf-8"),
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          env=env, cwd=temp, timeout=90)
    log = proc.stdout.decode("utf-8")
    assert proc.returncode == rc, (proc.returncode, argv, log[-600:])
    return log


def summary(stem):
    return json.loads((temp / (stem + ".uncertainty-summary.json")).read_bytes())


def worker(request, hide, expect_cpu):
    def job(stem, backend, cycles):
        return "\t".join(map(str, [SAMPLE, "--output", temp/stem, "--cycles", cycles,
                                   "--backend", backend, "--require-convergence"]))
    data = ["--ping", "--memory", job(request + "-eval", "auto", 0)]
    if expect_cpu:
        data.append(job(request + "-rejected", "gpu", 1))
    data.extend([job(request + "-fit", request, 20), "--trim", "QUIT"])
    log = call("--worker", "--backend", request, stdin="\n".join(data)+"\n", hide_gpu=hide)
    assert ("__XTR_WORKER_READY__\tCPU FP64" in log) == expect_cpu
    assert "Worker warm-up incomplete" not in log, log[:400]
    # Before the first real request, no disposable warm-up allocations remain.
    initial = next(row for row in log.splitlines() if row.startswith("__XTR_MEMORY__\t"))
    assert int(initial.split("\t")[1].split(",")[0]) == 0, initial
    assert ("Falling back to CPU FP64" in log) == (request == "auto" and hide)
    assert "__XTR_PONG__" in log and log.count("__XTR_MEMORY__") == 2
    codes = [int(row.split("\t")[1]) for row in log.splitlines() if row.startswith("__XTR_WORKER_DONE__")]
    assert codes == ([3, 2, 0] if expect_cpu else [3, 0]), codes
    assert summary(request + "-fit")["termination_reason"] == "shift_tests_passed"
    assert summary(request + "-eval")["termination_reason"] == "evaluation_only"
    assert "CUDA FP64" in log if not expect_cpu else "CPU FP64" in log


with TemporaryDirectory(prefix="XtalRefine tests ") as folder:
    temp = Path(folder)
    assert call("--version").strip() == "XtalRefine 0.14.0-beta.1"
    assert "CPU FP64" in call("--list-targets")
    assert "Falling back to CPU FP64" in call(SAMPLE, "--output", "fallback", hide_gpu=True)
    assert "CPU FP64" in summary("fallback")["arithmetic"]
    assert "ERROR:" in call(SAMPLE, "--output", "strict", "--backend", "gpu", hide_gpu=True, rc=2)
    assert not (temp/"strict.res").exists()
    assert "ERROR:" in call("--worker", "--backend", "gpu", hide_gpu=True, rc=2)
    assert "Falling back" not in call(SAMPLE, "--output", "host", "--backend", "cpu")
    assert "ERROR:" in call(SAMPLE, "--backend", "invalid", "--output", "bad", rc=2)
    assert not (temp/"bad.res").exists()
    assert "Falling back" not in call(temp/"missing.ins", "--output", "missing", rc=2, hide_gpu=True)
    for strict in (False, True):
        stem = "boundary-" + str(strict)
        flags = ["--require-convergence"] if strict else []
        call(ROOT / "tests/data/boundary/m.ins", "--backend", "cpu", "--output", stem,
             "--cycles", 20, *flags, rc=3 if strict else 0)
        assert (temp/(stem+".res")).exists() and summary(stem)["termination_reason"] == "boundary_review"
    worker("auto", True, True)
    worker("cpu", False, True)
    if args.gpu:
        assert "CUDA FP64" in call(SAMPLE, "--output", "auto-gpu")
        assert "CUDA FP64" in call(SAMPLE, "--output", "forced-gpu", "--backend", "gpu")
        worker("gpu", False, False)
    print("PASS versions, CPU fallback, strict modes, data errors, review and worker recovery")

