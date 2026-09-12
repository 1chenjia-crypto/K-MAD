#!/usr/bin/env python3
"""Self-contained tests: they use examples/smoke only, so no third-party
resource and no torch is needed.

    python tests/test_e_agent.py
"""
import os, shutil, subprocess, sys, tempfile, csv, json

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
SMOKE = os.path.join(ROOT, "examples", "smoke")
PY = sys.executable

from kmad.e_agent import config as C, enrichment as E, topology as T, evaluate as V

PASS = []


def check(name, cond, detail=""):
    if cond:
        PASS.append(name)
        print("  ok    %s" % name)
    else:
        print("  FAIL  %s  %s" % (name, detail))
        raise SystemExit(1)


def run(args):
    out = tempfile.mkdtemp()
    r = subprocess.run(
        [PY, "-m", "kmad.e_agent.run",
         "--modules", os.path.join(SMOKE, "modules.csv"),
         "--edges", os.path.join(SMOKE, "edges.csv"),
         "--resource-dir", os.path.join(SMOKE, "resources"),
         "--no-themes", "--out", out] + args,
        cwd=ROOT, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout); print(r.stderr)
        raise SystemExit("run failed: %s" % args)
    return out, r.stdout


def main():
    C.assert_config()
    check("config validates", True)
    check("Reactome is excluded",
          "Reactome" not in C.DATABASES
          and not any("reactome" in v.lower() for v in C.GMT_FILES.values()))

    # BH reproduces a published adjusted-p vector
    got = sorted(E.bh_adjust([0.0010757933, 0.0089642530, 0.0145437463,
                              0.0152684289, 0.0257906457, 0.0782395681, 0.1159165387]))
    exp = sorted([0.0075305532, 0.0267197505, 0.0267197505,
                  0.0267197505, 0.0361069040, 0.0912794961, 0.1159165387])
    check("BH matches reference values",
          all(abs(a - b) < 1e-9 for a, b in zip(got, exp)), str(got))

    import random
    random.seed(0)
    p = sorted(random.random() for _ in range(60))
    adj = E.bh_adjust(p)
    check("BH is monotone",
          all(adj[i] <= adj[i + 1] + 1e-12 for i in range(len(adj) - 1)))
    check("BH never exceeds 1", all(x <= 1.0 + 1e-12 for x in adj))
    check("BH of empty input is empty", E.bh_adjust([]) == [])

    # topology is order invariant
    adjg, nodes = T.load_graph(os.path.join(SMOKE, "edges.csv"))
    g = ["AAA%02d" % i for i in range(1, 9)]
    check("topology is gene-order invariant",
          T.module_metrics(g, adjg) == T.module_metrics(list(reversed(g)), adjg))
    m = T.module_metrics(g, adjg)
    check("dense module has low conductance", m["conductance"] < 0.2, str(m))

    # manuscript mode carries no composite score
    out, log = run(["--mode", "manuscript"])
    hdr = open(os.path.join(out, "module_evaluation.tsv")).readline()
    check("manuscript mode emits no CompositeScore", "CompositeScore" not in hdr, hdr)
    check("manuscript mode accepts the clean fixture", "ACCEPT" in log)
    for f in ("module_definitions.tsv", "module_evaluation.tsv",
              "parameter_advice.tsv", "E_AGENT_REPORT.md",
              "partition_verdict.json", "run_manifest.json"):
        check("wrote %s" % f, os.path.exists(os.path.join(out, f)))
    man = json.load(open(os.path.join(out, "run_manifest.json")))
    check("manifest records input checksums",
          len(man["inputs"]["module_file_sha256"]) == 64)
    check("manifest records no composite in manuscript mode",
          man["evaluation"]["composite_score"] is None)
    shutil.rmtree(out)

    # extended mode adds the advisory score
    out, log = run(["--mode", "extended"])
    hdr = open(os.path.join(out, "module_evaluation.tsv")).readline()
    check("extended mode emits CompositeScore", "CompositeScore" in hdr)
    vd = json.load(open(os.path.join(out, "partition_verdict.json")))
    check("composite is labelled advisory",
          "ranking aid" in vd["composite_note"])
    check("verdict binding is advisory",
          vd["binding"].startswith("advisory_only"))
    shutil.rmtree(out)

    # the same partition qualifies identically in both modes: the score must not
    # change the decision
    o1, l1 = run(["--mode", "manuscript"])
    o2, l2 = run(["--mode", "extended"])
    v1 = json.load(open(os.path.join(o1, "partition_verdict.json")))
    v2 = json.load(open(os.path.join(o2, "partition_verdict.json")))
    check("mode does not change the verdict",
          (v1["partition_qualifies"], v1["recommended_action"])
          == (v2["partition_qualifies"], v2["recommended_action"]))
    shutil.rmtree(o1); shutil.rmtree(o2)

    # over-split fixture must fail and produce actionable advice
    out = tempfile.mkdtemp()
    r = subprocess.run(
        [PY, "-m", "kmad.e_agent.run",
         "--modules", os.path.join(SMOKE, "modules_oversplit.csv"),
         "--edges", os.path.join(SMOKE, "edges.csv"),
         "--resource-dir", os.path.join(SMOKE, "resources"),
         "--no-themes", "--out", out], cwd=ROOT, capture_output=True, text=True)
    check("over-split run succeeds", r.returncode == 0, r.stderr[-400:])
    check("over-split does not qualify", "qualifies : False" in r.stdout)
    check("over-split recommends lowering resolution",
          "ADJUST_RESOLUTION_DOWN" in r.stdout)
    adv = list(csv.DictReader(open(os.path.join(out, "parameter_advice.tsv")),
                              delimiter="\t"))
    check("advice names R1", any(a["rule"] == "R1" for a in adv))
    check("every advice row carries a direction",
          all(a["direction"] for a in adv))
    check("every advice row is advisory",
          all(a["binding"] == "advisory_only" for a in adv))
    shutil.rmtree(out)

    # a partition CSV missing a column must fail with a clear message
    bad = tempfile.mkdtemp()
    p = os.path.join(bad, "bad.csv")
    open(p, "w").write("module,gene\nA,X\n")
    r = subprocess.run(
        [PY, "-m", "kmad.e_agent.run", "--modules", p,
         "--edges", os.path.join(SMOKE, "edges.csv"),
         "--resource-dir", os.path.join(SMOKE, "resources"), "--no-themes"],
        cwd=ROOT, capture_output=True, text=True)
    check("bad input is rejected", r.returncode != 0)
    check("bad input names the missing columns",
          "module_id" in (r.stdout + r.stderr))
    shutil.rmtree(bad)

    print("\nall %d checks passed" % len(PASS))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
