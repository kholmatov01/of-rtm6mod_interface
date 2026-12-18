"""Подготовить копию сетки в Ubuntu и проверить её без запуска RTMFoam."""

import filecmp
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile


def run_tool(case, *args):
    log = case / ("log." + args[0])
    with log.open("w") as out:
        result = subprocess.run(args, cwd=case, stdout=out, stderr=subprocess.STDOUT)
    text = log.read_text(errors="replace")
    if result.returncode or (args[0] == "checkMesh" and "Mesh OK." not in text):
        raise ValueError(f"{args[0]}: проверка не пройдена. Журнал: {log}\n{text[-1200:]}")
    return text


def scale_points(path):
    """Перевод мм в м только в файле points рабочей копии OpenFOAM."""
    data = path.read_text()
    if not re.search(r"\bformat\s+ascii\s*;", data):
        raise ValueError("Для пересчёта единиц нужен points в формате ASCII.")
    header = re.search(r"}\s*(?://[^\n]*\n\s*)*(\d+)\s*\(", data)
    if not header:
        raise ValueError("Не удалось определить количество точек в points.")

    def metres(match):
        xyz = match.group(1).split()
        if len(xyz) != 3:
            raise ValueError("Ожидались три координаты точки.")
        return "(" + " ".join(f"{float(x)/1000:.16g}" for x in xyz) + ")"

    points, count = re.subn(r"\(([^()]*)\)", metres, data[header.end():])
    if count != int(header[1]):
        raise ValueError("Количество пересчитанных точек не совпадает с заголовком.")
    path.write_text(data[:header.end()] + points)


def prepare(source, units, output):
    if units not in ("m", "mm"):
        raise ValueError('Укажите MESH_UNITS = "m" или "mm".')
    if source.is_dir():
        for name in ("points", "faces", "owner", "neighbour", "boundary"):
            if not (source / name).is_file():
                raise ValueError(f"В polyMesh отсутствует файл {name}.")
    elif source.suffix.lower() == ".msh":
        with source.open("rb") as f:
            if f.readline().strip() != b"$MeshFormat" or f.readline().split()[:2] != [b"2.2", b"0"]:
                raise ValueError("Экспортируйте сетку из Gmsh в формате MSH 2.2 ASCII.")
    else:
        raise ValueError("Ожидается файл .msh или каталог polyMesh.")

    case = Path(tempfile.mkdtemp(prefix="rtm-mesh-", dir="/tmp"))
    try:
        import_mesh(case, source, units, output)
    except Exception:
        print(f"Папка для диагностики в Ubuntu: {case}", file=sys.stderr)
        raise
    shutil.rmtree(case)


def import_mesh(case, source, units, output):
    mesh = case / "constant/polyMesh"
    mesh.parent.mkdir()
    (case / "system").mkdir()
    # Минимальные словари для утилит OpenFOAM, без настроек решателя.
    for name, body in {
        "controlDict": "application RTMFoam; startFrom startTime; startTime 0;\n"
                       "stopAt endTime; endTime 1; deltaT 1; writeControl timeStep;\n"
                       "writeInterval 1; writePrecision 16;",
        "fvSchemes": "gradSchemes {} divSchemes {} laplacianSchemes {}",
        "fvSolution": "solvers {}",
    }.items():
        header = f"FoamFile\n{{ version 2.0; format ascii; class dictionary; object {name}; }}\n"
        (case / "system" / name).write_text(header + body + "\n")

    if source.is_dir():
        shutil.copytree(source, mesh, copy_function=shutil.copyfile)
    else:
        shutil.copyfile(source, case / "mesh.msh")
        run_tool(case, "gmshToFoam", "mesh.msh")
    if units == "mm":
        scale_points(mesh / "points")

    report = run_tool(case, "checkMesh")
    for line in report.splitlines():
        if line.strip().startswith(("points:", "cells:", "Overall domain bounding box")):
            print(line.strip())
    print("Границы (число граней):")
    boundary = (mesh / "boundary").read_text()
    for name, count in re.findall(r'(?m)^\s*([^\s{}]+)\s*\{[^{}]*?\bnFaces\s+(\d+);', boundary):
        print(f"  {name}: {count}")
    zones = mesh / "cellZones"
    names = re.findall(r'(?m)^\s*([^\s{}]+)\s*\{\s*type\s+cellZone;', zones.read_text()) if zones.exists() else []
    print("Объёмные зоны:", ", ".join(names) or "нет")
    print("Проверка checkMesh пройдена. Координаты в метрах.")
    # Возвращаем только сетку и журналы. Технические словари остаются в WSL.
    shutil.copytree(mesh, output / "polyMesh", copy_function=shutil.copyfile)
    for log in case.glob("log.*"):
        shutil.copyfile(log, output / log.name)
    for original in mesh.rglob("*"):
        copy = output / "polyMesh" / original.relative_to(mesh)
        if original.is_file() and not filecmp.cmp(original, copy, shallow=False):
            raise OSError(f"Ошибка копирования {original.name}.")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    sys.stderr.reconfigure(encoding="utf-8")
    if len(sys.argv) != 4:
        raise SystemExit("Для выбора и подготовки задачи запустите app/run.py.")
    try:
        prepare(Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3]))
    except (OSError, ValueError) as error:
        raise SystemExit(f"Ошибка загрузки сетки: {error}")
