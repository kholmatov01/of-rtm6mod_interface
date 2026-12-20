"""Выбор задачи Windows. Для готового случая в Ubuntu: python run.py --case /путь."""

import argparse
import json
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile

from materials import fluid_options, validate_material
from conditions import condition_options
from numerics import validate_numerics

# Имя папки в tasks. Оба режима заменяют results после успешного переноса.
TASK = "channel_small"
MODE = "solve"  # prepare — только подготовка, solve — подготовка и расчёт
TASKS = Path(__file__).resolve().parents[1] / "tasks"


def run_case(case):
    """Запуск готового случая в WSL. Результаты записываются в него же."""
    # Сохраняем путь до активации OpenFOAM и вызываем проверенную сборку явно.
    command = r'''
case_dir="$1"
solver="$HOME/run/rtm-python/bin/RTMFoam"
if [[ ! -f "$case_dir/system/controlDict" ]]; then
    echo "Не найден файл $case_dir/system/controlDict" >&2
    exit 1
fi
if [[ ! -x "$solver" ]]; then
    echo "Не найден исполняемый файл $solver" >&2
    exit 1
fi
source "$HOME/OpenFOAM/of-rtm-6/etc/bashrc" || exit 1
exec "$solver" -case "$case_dir"
'''
    print(f"Расчёт в Ubuntu: {case}", flush=True)
    subprocess.run(["wsl.exe", "-d", "Ubuntu", "--exec", "bash", "-c",
                    command, "bash", case], check=True)
    print(f"Расчёт завершён. Результаты в Ubuntu: {case}")


def publish(new, results):
    """Замена на одном диске. До успешного переименования прежняя копия доступна."""
    previous = results.parent / ".previous-results"
    if previous.exists() or previous.is_symlink():
        raise ValueError(f"Проверьте сохранённую папку прошлого запуска: {previous}")
    try:
        if results.exists():
            results.rename(previous)
        new.rename(results)
    except (OSError, KeyboardInterrupt):
        if previous.exists() and not results.exists():
            previous.rename(results)
        raise
    if previous.exists():
        previous.rename(new.parent / "old")


def run_worker(args, new, results):
    # Отдельная группа исключает одновременную обработку Ctrl+C в Windows и WSL.
    flags = getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0)
    worker = subprocess.Popen(args, stdin=subprocess.PIPE, creationflags=flags)
    saved = False
    try:
        while worker.poll() is None:
            if not saved and (new.parent / "ready").exists():
                publish(new, results)
                saved = True
                worker.stdin.write(b"saved\n")
                worker.stdin.flush()
            try:
                worker.wait(timeout=0.2)
            except subprocess.TimeoutExpired:
                continue
        if worker.returncode:
            raise subprocess.CalledProcessError(worker.returncode, args)
        if not saved:
            raise RuntimeError("WSL не подтвердила копирование результатов.")
    finally:
        # EOF служит сигналом остановки для mesh.py, который дожидается выхода RTMFoam.
        worker.stdin.close()
        worker.wait()


def prepare_task(name, mode="prepare"):
    if mode not in ("prepare", "solve"):
        raise ValueError("MODE должен быть prepare или solve.")
    task = (TASKS / name).resolve()
    if task.parent != TASKS or not task.is_dir():
        raise ValueError(f"В tasks нет задачи {name!r}.")
    config = runpy.run_path(str(task / "config.py"))
    if not {"MESH", "MESH_UNITS"} <= config.keys():
        raise ValueError("В config.py нужны MESH и MESH_UNITS.")
    source = (task / config["MESH"]).resolve(strict=True)
    units = config["MESH_UNITS"]
    if units not in ("m", "mm"):
        raise ValueError('Укажите MESH_UNITS = "m" или "mm".')
    results = task / "results"
    if results.is_symlink() or results.resolve() != results or results in (source, *source.parents):
        raise ValueError("Сетка должна храниться вне results, а results — в папке задачи.")
    if results.exists() and not results.is_dir():
        raise ValueError("Имя results занято файлом.")
    options = dict(fluids=fluid_options(config), empty_patch=config.get("EMPTY_PATCH"))
    options.update(condition_options(config) or {})
    if "REINFORCEMENT" in config:
        validate_material(config["REINFORCEMENT"])
        options["materials"] = config["REINFORCEMENT"]
    settings = validate_numerics(config)
    if mode == "solve" and not settings:
        raise ValueError("Для solve нужны численные настройки. Для одной сетки выберите prepare.")
    if settings:
        if not all(options.get(k) for k in ("fluids", "materials", "initial", "boundaries")):
            raise ValueError("Для расчёта нужны RESIN, AIR, REINFORCEMENT, INITIAL и BOUNDARIES.")
        options["numerics"] = settings
        for key, value in settings.items():
            print(f"{key} = {value}")
        if settings["STOP"]["full_value"] is not None:
            if len({zone["porosity"] for zone in options["materials"].values()}) > 1:
                print("Внимание: fullValue усредняет alpha по объёму ячеек без учёта пористости.")
            if options["initial"]["alpha"] == 1:
                print("Начальная alpha = 1. Для нескольких шагов задайте full_value = None.")
    print(f"Задача: {name}\nРежим: {mode}\nСетка: {source} ({units})", flush=True)
    if results.exists():
        print(f"После успешного переноса будет заменена папка {results}", flush=True)
    command = r'''
script=$(wslpath -a "$1") || exit 1
mesh_path=$(wslpath -a "$2") || exit 1
units="$3"
output=$(wslpath -a "$4") || exit 1
mode="$5"
source "$HOME/OpenFOAM/of-rtm-6/etc/bashrc" || exit 1
exec python3 -u "$script" "$mesh_path" "$units" "$output" "$mode"
'''
    # До завершения проверки и копирования старый результат остаётся доступен.
    with tempfile.TemporaryDirectory(dir=task, prefix=".import-") as tmp:
        new = Path(tmp) / "new"
        (new.parent / "options.json").write_text(json.dumps(options), encoding="utf-8")
        script = Path(__file__).with_name("mesh.py").resolve()
        run_worker(["wsl.exe", "-d", "Ubuntu", "--exec", "bash", "-c", command,
                    "bash", str(script), str(source), units, str(new), mode], new, results)
    print(f"Результат: {results}")


def main():
    parser = argparse.ArgumentParser(description="Подготовка и запуск RTMFoam")
    choice = parser.add_mutually_exclusive_group()
    choice.add_argument("--task", default=TASK, help="имя папки в tasks")
    choice.add_argument("--case", help="запустить готовый расчёт в Ubuntu по абсолютному пути")
    parser.add_argument("--mode", choices=("prepare", "solve"), help="по умолчанию MODE из run.py")
    args = parser.parse_args()
    if args.case:
        if args.mode:
            parser.error("--mode используется только для задач Windows")
        run_case(args.case)
    else:
        prepare_task(args.task, args.mode or MODE)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    sys.stderr.reconfigure(encoding="utf-8")
    try:
        main()
    except subprocess.CalledProcessError as error:
        raise SystemExit(f"WSL завершила работу с ошибкой (код {error.returncode}).")
    except KeyboardInterrupt:
        print("Запуск прерван.", file=sys.stderr)
        raise SystemExit(130)
    except (OSError, ValueError, RuntimeError) as error:
        raise SystemExit(f"Ошибка: {error}")
