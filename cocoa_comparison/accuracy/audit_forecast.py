"""Reproduce the source audit of the forecast's projection defaults.

Downloads two small public source files at the reported Firecrown v1.16.2 tag,
or reads a supplied cache directory. The forecast and CCL are adjacent clones.
This establishes the posted code path, not the timing of an unknown runtime.
"""
import argparse
import ast
import hashlib
import json
from pathlib import Path
import urllib.request

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SOURCES = {
    "firecrown_1.16.2_two_point.py": "firecrown/likelihood/_two_point.py",
    "firecrown_1.16.2_theory.py": "firecrown/models/two_point/_theory.py",
}


def argument_default(function, name):
    args = function.args
    positional = args.posonlyargs+args.args
    for arg, default in zip(positional[-len(args.defaults):], args.defaults):
        if arg.arg == name:
            return ast.literal_eval(default)
    for arg, default in zip(args.kwonlyargs, args.kw_defaults):
        if arg.arg == name:
            return ast.literal_eval(default)
    raise ValueError("Default not found: " + name)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    a.cache.mkdir(parents=True, exist_ok=True)
    sources = {}
    parsed = {}
    for filename, path in SOURCES.items():
        url = "https://raw.githubusercontent.com/LSSTDESC/firecrown/v1.16.2/"+path
        target = a.cache/filename
        if not target.exists():
            with urllib.request.urlopen(url, timeout=30) as response:
                target.write_bytes(response.read())
        text = target.read_text()
        parsed[filename] = ast.parse(text)
        sources[filename] = dict(url=url, sha256=hashlib.sha256(target.read_bytes()).hexdigest())
    factory = ROOT/"firecrown_3x2pt_forecast/forecast_3x2pt.py"
    factory_ast = ast.parse(factory.read_text())
    calls = [n for n in ast.walk(factory_ast) if isinstance(n, ast.Call)
             and isinstance(n.func, ast.Name) and n.func.id == "TwoPoint"]
    if len(calls) != 3 or any(k.arg == "int_options" for n in calls for k in n.keywords):
        raise ValueError("Posted forecast factory changed; inspect its projection options")
    module = parsed["firecrown_1.16.2_two_point.py"]
    cls = next(n for n in module.body if isinstance(n, ast.ClassDef) and n.name == "TwoPoint")
    init = next(n for n in cls.body if isinstance(n, ast.FunctionDef) and n.name == "__init__")
    if argument_default(init, "int_options") is not None:
        raise ValueError("TwoPoint projection default changed")
    calc = next(n for n in module.body if isinstance(n, ast.FunctionDef) and n.name == "calculate_angular_cl")
    angular = next(n for n in ast.walk(calc) if isinstance(n, ast.Call)
                   and isinstance(n.func, ast.Attribute) and n.func.attr == "angular_cl")
    expansion = next(k.value for k in angular.keywords if k.arg is None)
    if not (isinstance(expansion, ast.IfExp) and isinstance(expansion.orelse, ast.Dict)
            and not expansion.orelse.keys):
        raise ValueError("Absent integration options no longer produce empty kwargs")
    theory = parsed["firecrown_1.16.2_theory.py"]
    assignments = [n for n in ast.walk(theory) if isinstance(n, ast.Assign)
                   and any(isinstance(t, ast.Attribute) and t.attr == "int_options" for t in n.targets)]
    if len(assignments) != 1 or not isinstance(assignments[0].value, ast.Name) or assignments[0].value.id != "int_options":
        raise ValueError("Theory integration option handling changed")
    ccl_source = ROOT/"CCL/pyccl/cells.py"
    ccl_ast = ast.parse(ccl_source.read_text())
    func = next(n for n in ccl_ast.body if isinstance(n, ast.FunctionDef) and n.name == "angular_cl")
    switch = argument_default(func, "l_limber")
    if switch != -1:
        raise ValueError("CCL angular_cl default is no longer all-Limber")
    report = dict(firecrown_version="1.16.2", sources=sources,
        forecast_factory=str(factory), factory_sha256=hashlib.sha256(factory.read_bytes()).hexdigest(),
        factory_sets_int_options=False, two_point_default_int_options=None,
        theory_preserves_int_options=True, absent_options_angular_cl_kwargs={},
        ccl_l_limber_default=switch,
        conclusion="The posted factory uses the all-Limber CCL default for gg and ggl; RSD does not enable non-Limber.",
        scope="Source audit; the reported runtime environment was not independently reproduced.")
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(json.dumps(report, indent=2)+"\n")
    print(report["conclusion"])


if __name__ == "__main__":
    main()
