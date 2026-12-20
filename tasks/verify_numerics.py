"""Проверка полных задач в WSL. Все запуски RTMFoam выполняются в /tmp."""

from pathlib import Path
import math
import re
import runpy
import shutil
import subprocess
import tempfile

from verify_conditions import BASE, ROOT, field, flux, generate
from materials import fluid_options, write_fluids, write_material
from numerics import validate_numerics, write_numerics


def example(case, name="channel"):
    # Для запуска нужны только три каталога, сгенерированные оболочкой.
    task = ROOT / name
    for folder in ("0", "constant", "system"):
        shutil.copytree(task / "results" / folder, case / folder)
    return runpy.run_path(str(task / "config.py"))


def execute(case, cfg):
    result = subprocess.run([BASE / "bin/RTMFoam"], cwd=case, text=True, timeout=180,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    log = result.stdout
    if result.returncode or not log.rstrip().endswith("End"):
        raise RuntimeError(log[-2000:])
    times = re.findall(r"^Time = (.+)$", log, re.M)
    assert times
    n = cfg["PIMPLE"]["outer_correctors"]
    if n > 1:
        assert log.count("PIMPLE: Iteration ") == len(times)*n
    folders = sorted([f for f in case.iterdir() if f.name[0].isdigit() and f.name != "0"],
                     key=lambda f: float(f.name))
    assert folders
    for folder in folders:
        for name in ("U", "p", "alpha.resin", "phi"):
            assert (folder / name).is_file()
    print(cfg["FLOW_MODEL"], "steps", len(times), "outer", n, "output", [f.name for f in folders])
    return folders, times, log


def samples(case, name, model):
    cfg = example(case, name)
    if cfg["FLOW_MODEL"] != model:
        cfg["FLOW_MODEL"] = model
        write_numerics(case, validate_numerics(cfg))
    folders, times, log = execute(case, cfg)
    saved = [float(p.name) for p in folders]
    if name == "channel":
        assert saved == [.01, .02, .03, .04, .05]
        dt = list(map(float, re.findall(r"^deltaT = (.+)$", log, re.M)))
        assert len(dt) == len(times) and 0 < min(dt) < max(dt) <= .00100000001
        for label, limit in (("", .15), ("Interface ", .3)):
            co = [float(x) for x in re.findall("^" + label + r"Courant Number mean: .* max: (.+)$", log, re.M)]
            print(label + "Co max", max(co), "dt range", min(dt), max(dt))
            assert 0 < max(co) <= limit + 1e-8
        a = field(folders[-1] / "alpha.resin", 360)
        x = .03 * sum(a)/360
        print("front mm", x*1000)
        assert abs(x/.01413800864685 - 1) < .01
    elif name == "channel_small":
        assert len(times) == 10 and saved == [.0005, .001]
        q = -sum(flux(folders[-1], "inlet", 16))
        print("inlet Q", q)
        assert abs(q/4e-8-1) < 1e-6
    else:
        assert len(times) == 1 and saved == [.001]
        q = -sum(flux(folders[-1], "inlet", 12))
        print("two zones Q", q)
        assert abs(q / (8e-7/3) - 1) < .005


def filled(case, n, steps=1, gradient=None):
    cfg = example(case, "channel")
    cfg["INITIAL"]["alpha"] = 1
    cfg["TIME"] = dict(end_time=.001*steps, delta_t=.001, adaptive=False)
    cfg["OUTPUT"] = dict(mode="steps", interval=1)
    cfg["STOP"] = dict(full_value=None, min_grad_alpha=gradient)
    cfg["PIMPLE"]["outer_correctors"] = n
    cfg["SOLVERS"]["pressure_tolerance"] = 1e-12
    generate(case, cfg)
    write_numerics(case, validate_numerics(cfg))
    folders, times, log = execute(case, cfg)
    if gradient is not None:
        assert "Liquid phase filling gradient" in log and len(times) == 2
        return
    assert len(times) == steps and "Cavity Filled." not in log
    u = field(folders[0]/"U", 360)[::3]
    error = max(abs(v/.03333333333333333-1) for v in u)
    print("first step U error %", 100*error)
    assert abs(error - (2/3)**n) < 1e-7
    if n == 60:
        # Смотрим только первый шаг. Критерий остановки не меняем.
        first = log.split("ExecutionTime =")[0]
        for iteration in first.split("PIMPLE: Iteration ")[1:]:
            index = int(iteration.splitlines()[0])
            if index in (1, 2, 10, 60):
                residual = re.search(r"p_rgh, Initial residual = ([^,]+)", iteration)[1]
                speed = re.search(r"max\(U\) (.+)", iteration)[1]
                print("iteration", index, "p_rgh initial residual", residual, "max U", speed)


def transport(case, cycles, stop=None):
    cfg = example(case)
    cfg["BOUNDARIES"]["inlet"] = dict(type="velocity_inlet", velocity=(.01, 0), alpha=1)
    cfg["TIME"] = dict(end_time=.1, delta_t=.005, adaptive=False)
    cfg["OUTPUT"] = dict(mode="time", interval=.025)
    cfg["PIMPLE"]["outer_correctors"] = 10
    cfg["STOP"] = dict(full_value=stop)
    cfg["VOF"] = dict(alpha_subcycles=cycles)
    generate(case, cfg)
    write_numerics(case, validate_numerics(cfg))
    folders, times, log = execute(case, cfg)
    if stop is None:
        assert list(map(float, times)) == [i/200 for i in range(1,21)]
        assert [float(p.name) for p in folders] == [.025,.05,.075,.1]
    else:
        assert "Cavity Filled." in log and "Liquid phase volume fraction" in log
        assert [float(p.name) for p in folders] == [.025,.035]
    assert log.count("MULES: Solving for alpha.resin") == cycles*10*len(times)
    a = field(folders[-1]/"alpha.resin", 360)
    x = .03 * sum(a)/360
    print("subcycles", cycles, "front mm", x*1000)
    assert abs(x/(.02*float(times[-1]))-1) < 1e-5


def predictor(case):
    # Генерируем эталонную геометрию, все словари решателя пишет оболочка.
    cfg = runpy.run_path(str(ROOT / "channel/config.py"))
    cfg.update(FLOW_MODEL="Brinkman", PIMPLE=dict(outer_correctors=240, momentum_predictor=True),
               TIME=dict(end_time=.001, delta_t=.001, adaptive=False),
               OUTPUT=dict(mode="steps", interval=1), STOP=dict(full_value=None))
    cfg["INITIAL"]["alpha"] = 1
    cfg["BOUNDARIES"]["walls"]["type"] = "no_slip"
    cfg["BOUNDARIES"]["inlet"]["pressure"] = 100100
    write_numerics(case, validate_numerics(cfg))
    (case/"system/blockMeshDict").write_text("""
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
convertToMeters 0.001;
vertices ((0 0 0)(100 0 0)(100 10 0)(0 10 0)(0 0 1)(100 0 1)(100 10 1)(0 10 1));
blocks (hex (0 1 2 3 4 5 6 7) domain (100 50 1) simpleGrading (1 1 1));
edges ();
boundary (
 inlet {type patch; faces ((0 4 7 3));}
 outlet {type patch; faces ((1 2 6 5));}
 walls {type wall; faces ((0 1 5 4)(3 7 6 2));}
 sides {type empty; faces ((0 3 2 1)(4 5 6 7));}
);
mergePatchPairs ();
""")
    subprocess.run(["blockMesh"], cwd=case, check=True, stdout=subprocess.DEVNULL)
    patches, report = generate(case, cfg)
    write_fluids(case, patches, fluid_options(cfg))
    material = dict(porosity=.5, angle=0, K1=1e-6, K2=1e-6, K3=1e-6)
    write_material(case, {"domain": material}, patches, report)
    folders, _, log = execute(case, cfg)
    assert "Solving for Ux" in log
    u = field(folders[-1]/"U", 5000)[::3]
    exact = [.01*(1-math.cosh((j+.5)*.2-5)/math.cosh(5)) for j in range(50) for _ in range(100)]
    error = max(abs(a-b) for a,b in zip(u,exact))/(.01*(1-1/math.cosh(5)))
    print("Brinkman max profile error %", 100*error)
    assert error < .005


def main():
    checks = [(samples, "channel", "Darcy"), (samples, "channel", "Brinkman"),
              (samples, "channel_small", "Darcy"), (samples, "channel_two", "Darcy"),
              (filled, 1), (filled, 10), (filled, 60, 3), (filled, 10, 4, 1e-6),
              (transport, 1), (transport, 2), (transport, 4),
              (transport, 1, .021), (predictor,)]
    for check, *args in checks:
        with tempfile.TemporaryDirectory() as work:
            check(Path(work), *args)
    print("All checks passed")


if __name__ == "__main__":
    main()
