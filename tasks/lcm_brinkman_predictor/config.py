"""Brinkman с предиктором скорости, общие условия опыта из lcm_darcy."""
from pathlib import Path
import runpy

base = Path(__file__).resolve().parents[1] / "lcm_darcy"
params = runpy.run_path(str(base / "config.py"))
globals().update({k: v for k, v in params.items() if k.isupper()})
MESH = "../lcm_darcy/permeameter.msh"
FLOW_MODEL = "Brinkman"
PIMPLE = dict(params["PIMPLE"], momentum_predictor=True)
