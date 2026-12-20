"""Запускать в WSL после подготовки channel, channel_small и channel_two."""

from pathlib import Path
import math
import re
import runpy
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "app"))
from conditions import condition_options, write_conditions
from materials import fluid_options, prepare_boundary, write_fluids, write_material

BASE = Path.home() / "run/rtm-python"
REFERENCE = BASE / "Darcy"
BRINKMAN = Path.home() / "run/diagnose.1kASvYX2/a-50"


def field(path, count):
    text = path.read_text().split("internalField")[1].split(";")[0]
    if "nonuniform" in text:
        text = text[text.index("("):]
        copies = 1
    else:
        text = text.split("uniform")[1]
        copies = count
    values = list(map(float, re.sub(r"[()]", " ", text).split())) * copies
    assert len(values) == count * (3 if path.name == "U" else 1)
    assert all(map(math.isfinite, values))
    return values


def flux(folder, patch, size):
    body = (folder / "phi").read_text().split("boundaryField")[1]
    value = re.search(r"\b" + patch + r"\s*\{[^}]*\bvalue\s+([^;]+)", body)[1]
    if value.startswith("uniform"):
        return [float(value.split()[1])] * size
    values = list(map(float, value.split("(")[1].split(")")[0].split()))
    assert len(values) == size
    return values


def setup(case, task="channel", reference=None):
    original = reference or REFERENCE
    shutil.copytree(original / "system", case / "system")
    src = reference or ROOT / task / "results"
    for folder in ("constant", "0"):
        shutil.copytree(src / folder, case / folder)
    for name in ("g", "turbulenceProperties"):
        shutil.copyfile(original / "constant" / name, case / "constant" / name)
    config = runpy.run_path(str(ROOT / task / "config.py"))
    if reference:
        config["BOUNDARIES"]["frontBack"] = config["BOUNDARIES"].pop("sides")
    return config


def generate(case, config):
    options = condition_options(config)
    mesh = case / "constant/polyMesh"
    patches = prepare_boundary(mesh, options.pop("empty_patch"))
    report = subprocess.check_output(["checkMesh"], cwd=case, text=True)
    assert "Mesh OK." in report
    write_conditions(case, patches, report, **options)
    return patches, report


def solve(case, model, iterations, dt=.001, steps=1):
    solution = case / "system/fvSolution"
    text = re.sub(r"flowModel\s+\w+;", f"flowModel {model};", solution.read_text())
    solution.write_text(re.sub(r"nOuterCorrectors\s+\d+;", f"nOuterCorrectors {iterations};", text))
    control = case / "system/controlDict"
    text = control.read_text()
    for key, value in (("endTime", dt*steps), ("deltaT", dt), ("writeInterval", 1)):
        text = re.sub(rf"\b{key}\s+[^;]+;", f"{key} {value:.12g};", text)
    control.write_text(text)
    result = subprocess.run([BASE / "bin/RTMFoam"], cwd=case, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(result.stdout[-1800:])
    times = sorted((p for p in case.iterdir() if p.name[0].isdigit() and float(p.name)>0),
                   key=lambda p: float(p.name))
    assert len(times) == steps and math.isclose(float(times[-1].name), dt*steps)
    return times


def reference_test(case, model):
    slip = model == "Darcy"
    config = setup(case, reference=REFERENCE if slip else BRINKMAN)
    config["INITIAL"]["alpha"] = 1
    if not slip:
        config["BOUNDARIES"]["walls"]["type"] = "no_slip"
        config["BOUNDARIES"]["inlet"]["pressure"] = 100100
    generate(case, config)
    out = solve(case, model, 60 if slip else 240)[0]
    ny = 10 if slip else 50
    u = field(out / "U", ny*100)
    exact = [.01 if slip else .01*(1-math.cosh((j+.5)*10/ny-5)/math.cosh(5))
             for j in range(ny) for _ in range(100)]
    peak = .01 if slip else .01*(1-1/math.cosh(5))
    err = max(abs(v-w) for v,w in zip(u[::3], exact))/peak
    print(model, "max profile error %", err*100)
    assert err < (1e-7 if slip else .005)


def front(case, model, mode, dt=.005, steps=100, iterations=10):
    cfg = setup(case)
    b = cfg["BOUNDARIES"]
    if mode == "velocity":
        b["inlet"] = dict(type="velocity_inlet", velocity=(.01, 0), alpha=1)
    elif mode == "flow":
        b["inlet"] = dict(type="flow_rate_inlet", flow_rate=1.2e-7, alpha=1)
    else:
        b["inlet"]["pressure"] = 106000
        cfg["AIR"]["mu"] = .01
    patches, _ = generate(case, cfg)
    write_fluids(case, patches, fluid_options(cfg))
    times = solve(case, model, iterations, dt, steps)
    q = [-sum(flux(folder, "inlet", 12)) for folder in times]
    for folder in (times[0], times[len(times)//2-1], times[-1]):
        t = float(folder.name)
        a = field(folder / "alpha.resin", 360)
        x = .03 * sum(a)/360
        ref = .01*t/.5
        if mode == "pressure":
            ref = (math.sqrt((.01*.03)**2 + 2*.09*1e-9*6000*t/.5) - .01*.03)/.09
        print(model, mode, t, "x mm", 1000*x, "exact", 1000*ref, "error %", (x/ref-1)*100)
        assert min(a) >= -1e-8 and max(a) <= 1+1e-8
        if mode == "pressure":
            assert abs(x/ref-1) < (.05 if folder == times[0] else .01)
        else:
            assert abs(x/ref-1) < 1e-6
    print("Q first/min/max", q[0], min(q), max(q))
    if mode != "pressure":
        assert max(abs(v/1.2e-7-1) for v in q) < 1e-5


def zones(case, model):
    from channel_two.verify import centers
    cfg = setup(case, "channel_two")
    cfg["INITIAL"]["alpha"] = {"domain2": 0, "domain1": 1}
    generate(case, cfg)
    x = centers(case / "constant/polyMesh", 360)
    a = field(case / "0/alpha.resin", 360)
    assert sum(a) == 180 and all(v == int(t < .015) for v,t in zip(a,x))
    out = solve(case, model, 30, dt=.0001)[0]
    moved = field(out / "alpha.resin", 360)
    print(model, "zones", sum(a), sum(moved))
    assert 180 < sum(moved) < 192


def walls(case, model, condition="fixedFluxPressure"):
    cfg = setup(case)
    cfg["INITIAL"]["alpha"] = 1
    patches, report = generate(case, cfg)
    cfg["REINFORCEMENT"]["domain"].update(K2=1e-10, angle=45)
    write_material(case, cfg["REINFORCEMENT"], patches, report)
    f = case / "0/p_rgh"
    f.write_text(f.read_text().replace("fixedFluxPressure", condition))
    folder = solve(case, model, 450)[0]
    leakage = sum(map(abs, flux(folder, "walls", 60)))
    q = -sum(flux(folder, "inlet", 12))
    print(model, condition, "abs wall flux", leakage, "Q", q, "ratio", leakage/q)
    assert q > 0 and leakage/q < 1e-8


def narrow(case, model):
    setup(case, "channel_small")
    out = solve(case, model, 5, dt=.0001)[0]
    q = -sum(flux(out, "inlet", 16))
    print(model, "narrow inlet Q", q)
    assert abs(q/4e-8-1) < 1e-6


def high_contrast(case, model):
    setup(case)
    # Настройки применяются только в тестовой копии.
    path = case / "system/controlDict"
    text = path.read_text().replace("adjustTimeStep no;", "adjustTimeStep yes;\nmaxCo 0.15;\nmaxDeltaT 0.001;")
    text = text.replace("writeControl timeStep;", "writeControl adjustableRunTime;")
    text = text.replace("endTime 0.001;", "endTime 0.05;").replace("deltaT 0.001;", "deltaT 1e-7;")
    path.write_text(text.replace("writeInterval 1;", "writeInterval 0.01;"))
    path = case / "system/fvSolution"
    path.write_text(path.read_text().replace("flowModel Darcy", "flowModel "+model)
                    .replace("nOuterCorrectors 60", "nOuterCorrectors 15"))
    result = subprocess.run([BASE / "bin/RTMFoam"], cwd=case, text=True, timeout=100,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(result.stdout[-1800:])
    print("steps",result.stdout.count("\nTime = "))
    for t in (.01,.02,.03,.04,.05):
        a = field(case / str(t) / "alpha.resin", 360)
        x = .03 * sum(a)/360
        mu = 1.8e-5
        ref = (math.sqrt((mu*.03)**2 + 2*(.1-mu)*1e-9*1e5*t/.5) - mu*.03)/(.1-mu)
        assert min(a) >= -1e-8 and max(a) <= 1+1e-8
        assert abs(x/ref - 1) < .01
        print(model, t, "x mm", 1000*x, "exact", 1000*ref, "error %", (x/ref-1)*100, "bounds", min(a),max(a))


def main():
    for model in ("Darcy", "Brinkman"):
        for check in (reference_test, zones, walls, narrow, high_contrast):
            with tempfile.TemporaryDirectory() as work:
                check(Path(work), model)
        with tempfile.TemporaryDirectory() as work:
            walls(Path(work), model, "zeroGradient")
        for mode in ("velocity", "flow", "pressure"):
            with tempfile.TemporaryDirectory() as work:
                front(Path(work), model, mode)
    print("All checks passed")


if __name__ == "__main__":
    main()
