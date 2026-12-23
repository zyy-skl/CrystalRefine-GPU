"""Check zero-cycle exports from XtalRefine and legacy CRG results.

Run 'python tests/cif_history.py' from a built source tree. Add '--gpu'
to use the selected GPU. Only the synthetic test fixtures are needed.
"""
import re

from smoke25 import backend, get, model, run, status, test


def tag(cif, key):
    values = re.findall(r"(?m)^_xtalrefine_" + key + r"[ \t]+'?([^'\s]+)'?\s*$", cif)
    if len(values) != 1:
        raise AssertionError((key, values))
    return values[0]


def res(folder):
    return (folder / "r.res").read_text(encoding="utf-8")


def check_zero(folder, previous, current="evaluation_only"):
    summary = status(folder)
    text = res(folder)
    cif = (folder / "r.cif").read_text(encoding="utf-8")
    screen = (folder / "log.txt").read_text(encoding="utf-8")
    check = (
        summary["termination_reason"] == tag(cif, "termination_reason") == current
        and summary["requested_cycles"] == summary["accepted_cycles"] == 0
        and tag(cif, "requested_cycles") == tag(cif, "accepted_cycles") == "0"
        and summary["previous_refinement_status"] == previous
        and tag(cif, "previous_refinement_status") == (previous or "?")
        and text.splitlines().count("REM XTR requested_cycles 0") == 1
        and text.splitlines().count("REM XTR status " + current) == 1
        and text.count("REM XTR status ") == 1
        and "REM CRG status" not in text
        and "Refined with CrystalRefine-GPU" not in text
        and "Review: Zero-cycle evaluation." in screen
        and "Convergence was not tested." in " ".join(cif.split())
        and "REM XTR WARNING zero-cycle evaluation." in text
        and text.count("REM XTR previous_status ") == int(bool(previous))
    )
    if previous:
        check = check and ("REM XTR previous_status " + previous) in text.splitlines()
    test(check, folder.name + " preserves separate current and historical status")


def main():
    fit = run("boundary", n=20)
    test(status(fit)["termination_reason"] == "boundary_review", "boundary fit")
    once = run("boundary", res(fit), "report")
    check_zero(once, "boundary_review")
    twice = run("boundary", res(once), "repeated")
    check_zero(twice, "boundary_review")
    test(get(once) == get(twice), "repeated evaluations preserve parameters and s.u.s")

    legacy = re.sub(r"REM Refined with XtalRefine [^\r\n]+",
                    "REM Refined with CrystalRefine-GPU 0.13.25.2", res(fit))
    legacy = legacy.replace("REM XTR status", "REM CRG status")
    exported = run("boundary", legacy, "legacy")
    check_zero(exported, "boundary_review")
    test(get(once) == get(exported), "legacy comments have no effect on the numerical result")

    initial = model("origin_explicit").replace("0.27 11.0 0.03", "0.27 11.0 9.999")
    negative = run("origin_explicit", initial, "negative", n=1)
    test(status(negative)["termination_reason"] == "npd_review", "fixed NPD atom")
    first = run("origin_explicit", res(negative), "negative_report")
    check_zero(first, "npd_review", "npd_review")
    again = run("origin_explicit", res(first), "negative_repeat")
    check_zero(again, "npd_review", "npd_review")
    # A newly non-positive input must carry both the current warning and
    # the original recorded boundary fit through subsequent exports.
    edited = initial.replace("CELL ", "REM CRG status boundary_review\nCELL ")
    both = run("origin_explicit", edited, "both")
    check_zero(both, "boundary_review", "npd_review")
    check_zero(run("origin_explicit", res(both), "both_repeat"), "boundary_review", "npd_review")

    clean = model("origin_explicit")
    check_zero(run("origin_explicit", clean, "no_history"), None)
    unrecognized = clean.replace("CELL ", "REM XTR status invented_by_user\nCELL ")
    check_zero(run("origin_explicit", unrecognized, "unknown"), None)
    marked = clean.replace("CELL ", "REM CRG status shift_tests_passed\nCELL ")
    check_zero(run("origin_explicit", marked, "old_pass"), "shift_tests_passed")
    conflict = marked.replace("CELL ", "REM XTR status npd_review\nCELL ")
    check_zero(run("origin_explicit", conflict, "conflict"), "ambiguous")

    # A fit with new cycles must be assessed independently.
    fresh = run("origin_explicit", res(first).replace("11 9.999", "11 0.03"), "fresh", n=4)
    test(status(fresh)["requested_cycles"] == 4
         and status(fresh)["accepted_cycles"] > 0
         and status(fresh)["previous_refinement_status"] is None
         and "REM XTR previous_status " not in res(fresh)
         and "REM XTR WARNING zero-cycle" not in res(fresh),
         "new fit replaces the previous assessment")
    print("CIF history checks passed", backend)


if __name__ == "__main__":
    main()

