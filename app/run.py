"""Выбор задачи Windows. Для готового случая в Ubuntu: python run.py --case /путь."""

import argparse
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile

# Имя папки в tasks. Настройки сетки находятся в config.py этой задачи.
TASK = "channel_small"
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


def prepare_task(name):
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
    print(f"Задача: {name}\nСетка: {source} ({units})", flush=True)
    command = r'''
script=$(wslpath -a "$1") || exit 1
mesh_path=$(wslpath -a "$2") || exit 1
units="$3"
output=$(wslpath -a "$4") || exit 1
source "$HOME/OpenFOAM/of-rtm-6/etc/bashrc" || exit 1
exec python3 "$script" "$mesh_path" "$units" "$output"
'''
    # До завершения проверки и копирования старый результат остаётся доступен.
    with tempfile.TemporaryDirectory(dir=task, prefix=".import-") as tmp:
        new = Path(tmp) / "new"
        script = Path(__file__).with_name("mesh.py").resolve()
        subprocess.run(["wsl.exe", "-d", "Ubuntu", "--exec", "bash", "-c", command,
                        "bash", str(script), str(source), units, str(new)], check=True)
        previous = task / ".previous-results"
        if previous.exists() or previous.is_symlink():
            raise ValueError(f"Проверьте сохранённую папку прошлого запуска: {previous}")
        if results.exists():
            results.rename(previous)
        try:
            new.rename(results)
        except OSError:
            if previous.exists():
                previous.rename(results)
            raise
        if previous.exists():
            previous.rename(Path(tmp) / "old")
    print(f"Результат: {results}")


def main():
    parser = argparse.ArgumentParser(description="Подготовка сетки задачи RTM")
    choice = parser.add_mutually_exclusive_group()
    choice.add_argument("--task", default=TASK, help="имя папки в tasks")
    choice.add_argument("--case", help="запустить готовый расчёт в Ubuntu по абсолютному пути")
    args = parser.parse_args()
    if args.case:
        run_case(args.case)
    else:
        prepare_task(args.task)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    sys.stderr.reconfigure(encoding="utf-8")
    try:
        main()
    except subprocess.CalledProcessError as error:
        raise SystemExit(f"WSL завершила работу с ошибкой (код {error.returncode}).")
    except (OSError, ValueError) as error:
        raise SystemExit(f"Ошибка: {error}")
