"""Проверка channel_two в WSL на временной копии однофазного случая Darcy."""

import math
import sys
import runpy
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
REINFORCEMENT = runpy.run_path(str(ROOT / "config.py"))["REINFORCEMENT"]
sys.path.insert(0, str(ROOT.parents[1] / "app"))
from materials import prepare_boundary, write_material

BASE = Path.home() / "run/rtm-python"
AREA = 0.012 * 0.001
SPEED = 1e5 / (0.1 * (0.015 / 1e-9 + 0.015 / 5e-10))


def run(case, *args):
    result = subprocess.run(args, cwd=case, text=True, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(result.stdout[-2000:])


def field(path, count=360):
    body = path.read_text().split("internalField")[1].split(";")[0]
    if "nonuniform" in body:
        body = body[body.index("(") + 1:body.rindex(")")]
        values = list(map(float, re.sub(r"[()]", " ", body).split()))
    else:
        values = list(map(float, body.split("uniform")[1].strip(" \n()").split())) * count
    size = 3 * count if path.name == "U" else count
    if len(values) != size or not all(map(math.isfinite, values)):
        raise ValueError(f"Unexpected data in {path}")
    return values


def flux(folder, patch):
    text = (folder / "phi").read_text().split("boundaryField")[1]
    value = re.search(r"\b" + patch + r"\s*\{[^}]*\bvalue\s+([^;]+)", text)[1]
    if value.startswith("uniform"):
        return 12 * float(value.split()[1])
    return sum(map(float, value.split("(")[1].split(")")[0].split()))


def refine(case, nx):
    """Два блока с общей гранью. Сгущение только по длине канала."""
    (case / "system/blockMeshDict").write_text("""FoamFile
{
    version 2.0;
    format ascii;
    class dictionary;
    object blockMeshDict;
}
convertToMeters 0.001;
vertices (
    (0 0 0)(15 0 0)(15 12 0)(0 12 0)(0 0 1)(15 0 1)(15 12 1)(0 12 1)
    (30 0 0)(30 12 0)(30 0 1)(30 12 1)
);
blocks (
    hex (0 1 2 3 4 5 6 7) domain1 (NX 12 1) simpleGrading (1 1 1)
    hex (1 8 9 2 5 10 11 6) domain2 (NX 12 1) simpleGrading (1 1 1)
);
edges ();
boundary (
    inlet {type patch; faces ((0 4 7 3));}
    outlet {type patch; faces ((8 9 11 10));}
    walls {type wall; faces ((0 1 5 4)(3 7 6 2)(1 8 10 5)(2 6 11 9));}
    sides {type empty; faces ((0 3 2 1)(4 5 6 7)(1 2 9 8)(5 10 11 6));}
);
mergePatchPairs ();
""".replace("NX", str(nx // 2)))
    run(case, "blockMesh")
    report = subprocess.check_output(["checkMesh"], cwd=case, text=True)
    assert "Mesh OK." in report
    patches = prepare_boundary(case / "constant/polyMesh", None)
    write_material(case, REINFORCEMENT, patches, report)


def centers(mesh, count):
    """На этой прямоугольной сетке центр грани sides имеет ту же X, что и ячейка."""
    def body(name):
        data = (mesh / name).read_text().split("}", 1)[1]
        return data[data.index("(")+1:data.rindex(")")]

    xs = [float(row.split()[0]) for row in re.findall(r"\(([^()]*)\)", body("points"))]
    faces = re.findall(r"\(([^()]*)\)", body("faces"))
    owners = list(map(int, body("owner").split()))
    start = int(re.search(r"sides\s*\{[^}]*startFace\s+(\d+)", (mesh / "boundary").read_text())[1])
    x = [None] * count
    for i in range(start, start + 2 * count):
        x[owners[i]] = sum(xs[int(j)] for j in faces[i].split()) / 4
    return x


def prepare(case, model, iterations, nx=30):
    for name in ("constant", "0", "system"):
        shutil.copytree(BASE / "Darcy" / name, case / name,
                        ignore=shutil.ignore_patterns("polyMesh"))
    if nx == 30:
        for name in ("constant", "0"):
            shutil.copytree(ROOT / "results" / name, case / name, dirs_exist_ok=True)
    else:
        refine(case, nx)
    for path in (case / "0").iterdir():
        path.write_text(path.read_text().replace("frontBack", "sides"))
    path = case / "system/fvSolution"
    path.write_text(path.read_text().replace("flowModel Darcy", "flowModel " + model)
                    .replace("nOuterCorrectors 60", f"nOuterCorrectors {iterations}"))
    x = centers(case / "constant/polyMesh", nx * 12)
    fiber = field(case / "0/fiberVolFraction", nx * 12)
    assert sum(t < .015 for t in x) == nx * 6
    assert all(v == (.6 if t < .015 else .4) for t, v in zip(x, fiber))
    return x


def steady(case, model, nx, iterations):
    x = prepare(case, model, iterations, nx)
    run(case, BASE / "bin/RTMFoam")
    out = case / "0.001"
    u = field(out / "U", len(x))
    p = field(out / "p", len(x))
    exact = [2e5 - .1 * SPEED * (min(t, .015) / 1e-9 + max(t-.015, 0) / 5e-10) for t in x]
    du = max(math.dist(u[i:i+3], (SPEED, 0, 0)) for i in range(0, len(u), 3)) / SPEED
    dp = max(abs(a-b) for a, b in zip(p, exact))
    qin, qout = -flux(out, "inlet"), flux(out, "outlet")
    worst = max(range(len(x)), key=lambda i: abs(u[3*i]-SPEED))
    slopes = []
    for left, right in ((.003, .012), (.018, .027)):
        points = sorted((t, v) for t, v in zip(x, p) if left < t < right)
        slopes.append((points[0][1]-points[-1][1]) / (points[-1][0]-points[0][0]))
    print(model, nx, iterations, "max U error %", 100*du, "at mm", x[worst]*1000,
          "max p error Pa", dp, "Q error %", 100*(qin/(SPEED*AREA)-1),
          "imbalance %", 100*(qin-qout)/qin, "gradient ratio", slopes[1]/slopes[0])


def control(case, model, same_k):
    """По очереди исключаем скачок проницаемости и скачок пористости."""
    prepare(case, model, 150)
    materials = {name: data.copy() for name, data in REINFORCEMENT.items()}
    if same_k:
        materials["domain2"]["angle"] = 0
    else:
        materials["domain2"]["porosity"] = 0.4
    patches = prepare_boundary(case / "constant/polyMesh", None)
    write_material(case, materials, patches, (ROOT / "results/log.checkMesh").read_text())
    run(case, BASE / "bin/RTMFoam")
    u = field(case / "0.001/U")[::3]
    target = 1e5 * 1e-9 / (.1 * .03) if same_k else SPEED
    print(model, "same K" if same_k else "same porosity",
          "max Ux error %", 100*max(abs(v/target-1) for v in u))


def transport(case, model, dt):
    """Одинаковая вязкость фаз. Сравнение с притоком до достижения выхода."""
    x = prepare(case, model, 6)
    air = case / "constant/thermophysicalProperties.air"
    air.write_text(re.sub(r"\bmu\s+[^;]+;", "mu 0.1;", air.read_text()))
    u = case / "0/U"
    u.write_text(u.read_text().replace("uniform (0 0 0)", f"uniform ({SPEED} 0 0)"))
    alpha = case / "0/alpha.resin"
    alpha.write_text(re.sub(r"internalField\s+uniform\s+1(?:\.0+)?;", "internalField uniform 0;",
                            alpha.read_text()))
    control = case / "system/controlDict"
    control.write_text(control.read_text().replace("endTime 0.001", "endTime 0.45")
                       .replace("deltaT 0.001", f"deltaT {dt}"))
    run(case, BASE / "bin/RTMFoam")
    folders = sorted((p for p in case.iterdir() if re.fullmatch(r"0\.\d+",p.name)),key=lambda p:float(p.name))
    assert len(folders) == round(.45/dt)
    volume = 0
    pores = [1-v for v in field(case / "0/fiberVolFraction")]
    for folder in folders:
        a = field(folder / "alpha.resin")
        volume -= dt * flux(folder, "inlet")
        if folder.name in ("0.15","0.3","0.45"):
            stored = sum(v*b for v,b in zip(pores,a))*1e-9
            print(model, dt,folder.name, "storage",stored,"in",volume,"difference %",100*(stored/volume-1),
                  "outlet alpha",max(b for t,b in zip(x,a) if t>.029))


if __name__ == "__main__":
    for model in ("Darcy", "Brinkman"):
        for nx, iterations in ((30, 150), (30, 450), (60, 150), (120, 150)):
            with tempfile.TemporaryDirectory() as work:
                steady(Path(work), model, nx, iterations)
        for same_k in (True, False):
            with tempfile.TemporaryDirectory() as work:
                control(Path(work), model, same_k)
        for dt in (.005, .0025):
            with tempfile.TemporaryDirectory() as work:
                transport(Path(work), model, dt)
