"""Проверка из Windows на временной копии channel, без замены пользовательских результатов."""

from pathlib import Path
import math
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
RUN = ROOT.parent / "app/run.py"

# Используем только в дочернем процессе проверки. Недопустимая модель после
# валидации вызывает реальную ошибку в porousUEqn.H на копии случая.
FAIL = """
import run, sys
original = run.validate_numerics
def invalid(cfg):
    opts = original(cfg)
    opts['FLOW_MODEL'] = 'InvalidTestModel'
    return opts
run.validate_numerics = invalid
run.prepare_task(sys.argv[1], 'solve')
"""

# Имитируем Ctrl+C только в тестовом Python после получения первой строки PIMPLE.
INTERRUPT = """
import run, sys, threading, _thread
def interrupt():
    if sys.stdin.readline():
        _thread.interrupt_main()
threading.Thread(target=interrupt, daemon=True).start()
try:
    run.prepare_task(sys.argv[1], 'solve')
except KeyboardInterrupt:
    sys.exit(130)
"""


def launch(task, mode="solve", probe=None):
    cmd = [sys.executable, "-X", "utf8", "-u"]
    if probe:
        cmd.extend(["-c", probe, task.name])
    else:
        cmd.extend([str(RUN), "--task", task.name, "--mode", mode])
    with subprocess.Popen(cmd, cwd=RUN.parent, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT) as proc:
        transcript = bytearray()
        live = False
        for line in proc.stdout:
            transcript.extend(line)
            if not live and b"PIMPLE: Iteration 1" in line:
                live = proc.poll() is None
                if probe == INTERRUPT:
                    proc.stdin.write(b"interrupt\n")
                    proc.stdin.flush()
        code = proc.wait()
    data = bytes(transcript).replace(b"\r\n", b"\n")
    assert (code == 0) == (probe is None), (code, data[-1500:].decode(errors="replace"))
    work = re.search(rb"/tmp/rtm-case-[a-zA-Z0-9_-]+", data)[0].decode()
    if probe:
        if probe == INTERRUPT:
            assert live and code == 130
        else:
            assert b"InvalidTestModel" in data
        # Сохранённый журнал и отсутствие работающего процесса именно этого случая.
        check = """import sys, subprocess
from pathlib import Path
p = Path(sys.argv[1])
log = (p/'log.RTMFoam').read_bytes()
assert b'PIMPLE: Iteration' in log
assert sys.argv[2].encode() in log
processes = subprocess.run(['ps','-C','RTMFoam','-o','args='], capture_output=True, text=True)
assert processes.returncode in (0, 1)
assert str(p) not in processes.stdout
"""
        subprocess.run(["wsl.exe", "-d", "Ubuntu", "-e", "python3", "-c", check, work,
                        "InvalidTestModel" if probe == FAIL else "PIMPLE: Iteration 1"], check=True)
        print("failure" if probe == FAIL else "interrupted", "diagnostics", work)
        return
    results = task / "results"
    assert all((results / name).is_dir() for name in ("0", "constant", "system"))
    log = results / "log.RTMFoam"
    if mode == "prepare":
        assert not log.exists() and not live
        print("prepare OK")
        return
    raw = log.read_bytes()
    assert live and raw.rstrip().endswith(b"End") and raw in data
    assert raw.count(b"\nTime = ") == 103
    for name in ("0.01", "0.02", "0.03", "0.04", "0.05"):
        assert all((results / name / f).is_file() for f in ("U", "p", "alpha.resin", "phi"))
    alpha = (results / "0.05/alpha.resin").read_text().split("internalField")[1].split(";")[0]
    values = list(map(float, alpha.split("(")[1].split(")")[0].split()))
    x = 30 * sum(values)/len(values)
    assert len(values) == 360 and math.isclose(x, 14.13800865, rel_tol=.01)
    print("solve OK, final front (mm)", x, "log bytes", len(raw))


def snapshot(folder):
    return {f.relative_to(folder): f.read_bytes() for f in folder.rglob("*") if f.is_file()}


def main():
    with tempfile.TemporaryDirectory(dir=ROOT, prefix=".verify-") as tmp:
        task = Path(tmp)
        cfg = task / "config.py"
        source = ROOT / "channel"
        shutil.copyfile(source / "channel.msh", task / "channel.msh")
        shutil.copyfile(source / "config.py", cfg)
        launch(task, "prepare")
        results = task / "results"
        for model in ("Darcy", "Brinkman"):
            with cfg.open("a", encoding="utf-8") as f:
                f.write(f'\nFLOW_MODEL = "{model}"\n')
            (results / "previous-mark").touch()
            launch(task)
            assert not (results / "previous-mark").exists()
            assert f"flowModel {model};" in (results / "system/fvSolution").read_text()
        backup = snapshot(results)
        launch(task, probe=FAIL)
        assert snapshot(results) == backup
        with cfg.open("a", encoding="utf-8") as f:
            f.write('\nPIMPLE["outer_correctors"] = 1000\n')
        launch(task, probe=INTERRUPT)
        assert snapshot(results) == backup
        print("Previous results preserved after both failures")


if __name__ == "__main__":
    main()
