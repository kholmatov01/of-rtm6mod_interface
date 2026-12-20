"""Подготовка, запуск и проверка копии расчётного случая в Ubuntu."""

import filecmp
import json
from pathlib import Path
import re
import select
import shutil
import subprocess
import sys
import tempfile

from materials import prepare_boundary, write_fluids, write_material
from conditions import write_conditions
from numerics import write_numerics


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


SOLVER = Path.home() / "run/rtm-python/bin/RTMFoam"


def prepare_case(case, source, units, materials=None, empty_patch=None, fluids=None,
                 initial=None, boundaries=None, numerics=None):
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

    has_fields = materials is not None or fluids is not None or initial is not None
    if has_fields:
        patches = prepare_boundary(mesh, empty_patch)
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
    if materials is not None:
        write_material(case, materials, patches, report)
    if fluids is not None:
        write_fluids(case, patches, fluids)
    if initial is not None:
        write_conditions(case, patches, report, initial, boundaries)
        print("Подготовлены U, p, p_rgh, alpha.resin и cure.")
    if numerics is not None:
        # Заменяем временные словари импорта только после проверки сетки.
        write_numerics(case, numerics)
        print("Подготовлены system, constant/g и constant/turbulenceProperties.")


def run_solver(case, control):
    """stdin соединён с run.py. Его закрытие означает отмену, даже если решатель молчит."""
    if not SOLVER.is_file():
        raise FileNotFoundError(f"Не найден решатель: {SOLVER}")
    print(f"Запуск {SOLVER} -case {case}", flush=True)
    with (case / "log.RTMFoam").open("wb") as log:
        process = subprocess.Popen(
            [SOLVER, "-case", case], cwd=case, stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, start_new_session=True,
        )
        try:
            while True:
                ready, _, _ = select.select([control, process.stdout], [], [])
                if control in ready:
                    raise KeyboardInterrupt
                chunk = process.stdout.read1(65536)
                if not chunk:
                    break
                log.write(chunk)
                log.flush()
                sys.stdout.buffer.write(chunk)
                sys.stdout.buffer.flush()
            status = process.wait()
        finally:
            if process.poll() is None:
                process.terminate()
                try:
                    process.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    process.kill()
                    process.wait()
            process.stdout.close()
    if status:
        raise RuntimeError(f"Код завершения RTMFoam: {status}. Журнал: {case / 'log.RTMFoam'}")


def export_case(case, output, complete):
    """Передаём поля всех моментов времени и проверяем каждый файл побайтно."""
    output.mkdir()

    def verified_copy(src, dst):
        shutil.copyfile(src, dst)
        if not filecmp.cmp(src, dst, shallow=False):
            raise OSError(f"Ошибка копирования {src}.")
        return dst

    if (case / "0").is_dir():
        for folder in case.iterdir():
            if folder.is_dir() and (folder.name != "system" or complete):
                shutil.copytree(folder, output / folder.name, copy_function=verified_copy)
    else:
        # Прежний формат для задачи, содержащей только сетку.
        shutil.copytree(case / "constant/polyMesh", output / "polyMesh", copy_function=verified_copy)
    for log in case.glob("log.*"):
        verified_copy(log, output / log.name)


def process_task(source, units, output, mode):
    options = json.loads((output.parent / "options.json").read_text(encoding="utf-8"))
    case = Path(tempfile.mkdtemp(prefix="rtm-case-", dir="/tmp"))
    print(f"Рабочая папка Ubuntu: {case}", flush=True)
    control = sys.stdin.buffer
    try:
        prepare_case(case, source, units, **options)
        if mode == "solve":
            run_solver(case, control)
        print("Перенос и проверка файлов в Windows...", flush=True)
        export_case(case, output, "numerics" in options)
        # Windows подтверждает замену results. При обрыве связи сохраняем исходный случай.
        (output.parent / "ready").touch()
        if control.readline().strip() != b"saved":
            raise KeyboardInterrupt
    except (Exception, KeyboardInterrupt):
        print(f"Рабочая папка сохранена в Ubuntu: {case}", file=sys.stderr)
        raise
    shutil.rmtree(case)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    sys.stderr.reconfigure(encoding="utf-8")
    if len(sys.argv) != 5 or sys.argv[4] not in ("prepare", "solve"):
        raise SystemExit("Для выбора и подготовки задачи запустите app/run.py.")
    try:
        process_task(Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3]), sys.argv[4])
    except KeyboardInterrupt:
        raise SystemExit(130)
    except (OSError, ValueError, RuntimeError) as error:
        raise SystemExit(f"Ошибка выполнения задачи: {error}")
