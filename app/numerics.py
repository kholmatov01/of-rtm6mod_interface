"""Настройки расчёта RTMFoam и генерация словарей OpenFOAM 6."""

import math

from materials import positive


# None у обязательных полей не используется как значение по умолчанию.
REQUIRED = {
    "TIME": {"end_time", "delta_t", "adaptive"},
    "OUTPUT": {"mode", "interval"},
    "PIMPLE": {"outer_correctors", "momentum_predictor"},
}
DEFAULTS = {
    "TIME": {"max_co": 0.15, "max_alpha_co": 0.3},
    "OUTPUT": {},
    "STOP": {"full_value": 0.999, "min_grad_alpha": None},
    "PIMPLE": {"correctors": 2, "non_orthogonal_correctors": 0},
    "VOF": {"alpha_correctors": 1, "alpha_subcycles": 1, "c_alpha": 1.0},
    "SOLVERS": {"pressure_tolerance": 1e-10, "pressure_max_iter": 1000},
}


def integer(name, value, minimum=1):
    if type(value) is not int or value < minimum:
        raise ValueError(f"{name}: требуется целое число от {minimum}.")


def write_schedule(time, output):
    if output["mode"] == "steps":
        integer("OUTPUT.interval", output["interval"])
        return "timeStep", output["interval"]
    if output["mode"] != "time":
        raise ValueError('OUTPUT.mode: укажите "time" или "steps".')
    positive("OUTPUT.interval", output["interval"])
    if time["adaptive"]:
        return "adjustableRunTime", output["interval"]
    ratio = output["interval"] / time["delta_t"]
    if not math.isfinite(ratio) or round(ratio) < 1 or abs(ratio - round(ratio)) > 1e-8:
        raise ValueError("При фиксированном шаге OUTPUT.interval должен быть кратен TIME.delta_t.")
    return "timeStep", round(ratio)


def validate_numerics(config):
    """Вернуть полные настройки. Задачи без численных блоков остаются в режиме подготовки."""
    if not (DEFAULTS.keys() | {"FLOW_MODEL"}).intersection(config):
        return None
    model = config.get("FLOW_MODEL")
    if model not in ("Darcy", "Brinkman"):
        raise ValueError('FLOW_MODEL должен быть "Darcy" или "Brinkman".')
    settings = {"FLOW_MODEL": model}
    for name, defaults in DEFAULTS.items():
        data = config.get(name, {})
        if not isinstance(data, dict):
            raise ValueError(f"{name}: нужен словарь.")
        required = REQUIRED.get(name, set())
        missing = required - data.keys()
        if missing:
            raise ValueError(f"{name}: укажите {', '.join(sorted(missing))}.")
        extra = data.keys() - defaults.keys() - required
        if name == "TIME":
            extra.discard("max_delta_t")
        if extra:
            raise ValueError(f"{name}: неизвестные настройки {extra}.")
        settings[name] = {**defaults, **data}

    t, p, v = settings["TIME"], settings["PIMPLE"], settings["VOF"]
    if type(t["adaptive"]) is not bool or type(p["momentum_predictor"]) is not bool:
        raise ValueError("Для adaptive и momentum_predictor допустимы только True и False.")
    for key in ("end_time", "delta_t", "max_co", "max_alpha_co"):
        positive("TIME." + key, t[key])
    if t["adaptive"] or "max_delta_t" in t:
        positive("TIME.max_delta_t", t.get("max_delta_t"))
    if t["adaptive"] and t["delta_t"] > t["max_delta_t"]:
        raise ValueError("Начальный delta_t превышает max_delta_t.")
    if not t["adaptive"] and t["delta_t"] > t["end_time"]:
        raise ValueError("Фиксированный delta_t превышает end_time.")
    write_schedule(t, settings["OUTPUT"])
    for key in ("outer_correctors", "correctors"):
        integer("PIMPLE." + key, p[key])
    integer("PIMPLE.non_orthogonal_correctors", p["non_orthogonal_correctors"], 0)
    for key in ("alpha_correctors", "alpha_subcycles"):
        integer("VOF." + key, v[key])
    c = v["c_alpha"]
    if type(c) not in (int, float) or not math.isfinite(c) or c < 0:
        raise ValueError("VOF.c_alpha должен быть неотрицательным конечным числом.")
    solvers = settings["SOLVERS"]
    positive("SOLVERS.pressure_tolerance", solvers["pressure_tolerance"])
    integer("SOLVERS.pressure_max_iter", solvers["pressure_max_iter"])
    stop = settings["STOP"]
    if stop["full_value"] is not None:
        positive("STOP.full_value", stop["full_value"])
        if stop["full_value"] >= 1:
            raise ValueError("RTMFoam проверяет строгое превышение full_value. Задайте порог < 1 или None.")
    if stop["min_grad_alpha"] is not None:
        positive("STOP.min_grad_alpha", stop["min_grad_alpha"])
    return settings


def dictionary(path, body, kind="dictionary"):
    path.write_text(f"""FoamFile
{{
    version 2.0;
    format ascii;
    class {kind};
    object {path.name};
}}

{body.strip()}
""", encoding="ascii")


def switch(value):
    return "yes" if value else "no"


def write_control_dict(case, settings):
    time, stop = settings["TIME"], settings["STOP"]
    mode, interval = write_schedule(time, settings["OUTPUT"])
    full = 2 if stop["full_value"] is None else stop["full_value"]
    gradient = 0 if stop["min_grad_alpha"] is None else stop["min_grad_alpha"]
    max_dt = f"maxDeltaT {time['max_delta_t']};\n" if time["adaptive"] else ""
    dictionary(case / "system/controlDict", f"""
application RTMFoam;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime {time['end_time']};
deltaT {time['delta_t']};
adjustTimeStep {switch(time['adaptive'])};
maxCo {time['max_co']};
maxAlphaCo {time['max_alpha_co']};
{max_dt}
writeControl {mode};
writeInterval {interval};
writeFormat ascii;
writePrecision 15;
writeCompression off;
timePrecision 12;
runTimeModifiable no;

fullValue {full};
minGradAlphaValue {gradient};
""")


def write_fv_schemes(case):
    dictionary(case / "system/fvSchemes", """
ddtSchemes
{
    default Euler;
    ddt(U) steadyState;
}
gradSchemes { default Gauss linear; }
divSchemes
{
    div(phi,alpha) Gauss vanLeer;
    div(phirb,alpha) Gauss linear;
    div(phi,p) Gauss vanLeer;
    div(rhoPhi,U) Gauss vanLeerV;
    div(phi,thermo:rho.resin) Gauss linear;
    div(phi,thermo:rho.air) Gauss linear;
    div(rhoPhi,T) Gauss vanLeer;
    div(rhoPhi,K) Gauss linear;
    div(rhoPhi,cure) Gauss vanLeer;
    div((phi+meshPhi),p) Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")


def write_fv_solution(case, settings):
    p, v, s = settings["PIMPLE"], settings["VOF"], settings["SOLVERS"]
    predictor = """
    "(U|UFinal)"
    {
        solver smoothSolver;
        smoother symGaussSeidel;
        tolerance 1e-12;
        relTol 0;
        maxIter 1;
        nSweeps 1;
    }""" if p["momentum_predictor"] else ""
    dictionary(case / "system/fvSolution", f"""
solvers
{{{predictor}
    alpha.resin
    {{
        nAlphaCorr {v['alpha_correctors']};
        nAlphaSubCycles {v['alpha_subcycles']};
        cAlpha {v['c_alpha']};
    }}
    "(p_rgh|p_rghFinal)"
    {{
        solver PCG;
        preconditioner DIC;
        tolerance {s['pressure_tolerance']};
        relTol 0;
        maxIter {s['pressure_max_iter']};
    }}
}}

PIMPLE
{{
    flowModel {settings['FLOW_MODEL']};
    momentumPredictor {switch(p['momentum_predictor'])};
    transonic no;
    nUCorrectors 0;
    nOuterCorrectors {p['outer_correctors']};
    nCorrectors {p['correctors']};
    nNonOrthogonalCorrectors {p['non_orthogonal_correctors']};
}}
relaxationFactors {{ equations {{ "U.*" 1; }} }}
""")


def write_environment(case):
    dictionary(case / "constant/g", """
dimensions [0 1 -2 0 0 0 0];
value (0 0 0);
""", "uniformDimensionedVectorField")
    dictionary(case / "constant/turbulenceProperties", "simulationType laminar;")


def write_numerics(case, settings):
    (case / "system").mkdir(exist_ok=True)
    (case / "constant").mkdir(exist_ok=True)
    write_control_dict(case, settings)
    write_fv_schemes(case)
    write_fv_solution(case, settings)
    write_environment(case)
