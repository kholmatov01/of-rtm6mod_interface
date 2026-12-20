"""Начальные поля и условия на границах для плоских задач без гравитации."""

import math
import re

from materials import positive, vector, write_field, zone_field


PARAMETERS = {
    "pressure_inlet": {"pressure", "alpha"},
    "velocity_inlet": {"velocity", "alpha"},
    "flow_rate_inlet": {"flow_rate", "alpha"},
    "pressure_outlet": {"pressure"},
    "slip": set(),
    "no_slip": set(),
    "empty": set(),
}


def number(x):
    return type(x) in (float, int) and math.isfinite(x)


def validate_values(label, data):
    if "velocity" in data:
        u = data["velocity"]
        if not isinstance(u, (list, tuple)) or len(u) != 2 or not all(map(number, u)):
            raise ValueError(f"{label}: velocity задаётся парой (Ux, Uy) в м/с.")
    for key in ("flow_rate", "pressure"):
        if key in data:
            positive(f"{label}.{key}", data[key])
    if "alpha" in data:
        a = data["alpha"]
        if not number(a) or not 0 <= a <= 1:
            raise ValueError(f"{label}: alpha должна быть от 0 до 1.")


def condition_options(config):
    if not {"INITIAL", "BOUNDARIES"}.intersection(config):
        return None
    initial = config.get("INITIAL")
    if not isinstance(initial, dict) or set(initial) != {"pressure", "velocity", "alpha"}:
        raise ValueError("В INITIAL нужны velocity, pressure и alpha.")
    a = initial["alpha"]
    if isinstance(a, dict):
        if not a:
            raise ValueError("INITIAL.alpha: отсутствуют значения по зонам.")
        for zone, value in a.items():
            if not isinstance(zone, str) or not re.fullmatch(r"[a-zA-Z0-9_-]+", zone):
                raise ValueError(f"INITIAL.alpha: недопустимое имя зоны {zone!r}.")
            validate_values(f"INITIAL.alpha[{zone}]", {"alpha": value})
        validate_values("INITIAL", {"velocity": initial["velocity"], "pressure": initial["pressure"]})
    else:
        validate_values("INITIAL", initial)

    boundaries = config.get("BOUNDARIES")
    if not isinstance(boundaries, dict) or not boundaries:
        raise ValueError("Задайте BOUNDARIES для всех внешних границ.")
    for patch, spec in boundaries.items():
        kind = spec.get("type") if isinstance(spec, dict) else None
        if not isinstance(patch, str) or not isinstance(kind, str) or kind not in PARAMETERS:
            raise ValueError(f"{patch}: неизвестный тип границы {kind!r}.")
        required = PARAMETERS[kind] | {"type"}
        if set(spec) != required:
            raise ValueError(f"{patch}: для {kind} нужны только {', '.join(sorted(required))}.")
        validate_values(patch, spec)
    if not any("pressure" in b for b in boundaries.values()):
        raise ValueError("Нужна хотя бы одна граница с заданным давлением.")
    empty = [p for p, spec in boundaries.items() if spec["type"] == "empty"]
    if not empty:
        raise ValueError("Укажите в BOUNDARIES границу типа empty по толщине.")
    if "EMPTY_PATCH" in config and config["EMPTY_PATCH"] not in empty:
        raise ValueError("EMPTY_PATCH противоречит BOUNDARIES.")
    return {"initial": initial, "boundaries": boundaries, "empty_patch": empty}


def check_patches(patches, boundaries):
    missing = patches.keys() - boundaries.keys()
    extra = boundaries.keys() - patches.keys()
    if missing or extra:
        raise ValueError(f"Без условий: {sorted(missing)}. Отсутствуют в сетке: {sorted(extra)}.")
    for name, mesh_type in patches.items():
        kind = boundaries[name]["type"]
        if mesh_type not in ("patch", "wall", "empty") or (mesh_type == "empty") != (kind == "empty"):
            raise ValueError(f"{name}: тип сетки {mesh_type} несовместим с {kind}.")


def velocity(u):
    return vector((*u, 0))


def patch_fields(spec):
    kind = spec["type"]
    if kind == "empty":
        return {key: "empty" for key in ("U", "p", "p_rgh", "alpha.resin", "cure")}
    fields = dict.fromkeys(("U", "p", "p_rgh", "alpha.resin", "cure"), "zeroGradient")
    if "pressure" in spec:
        fields["p"] = fields["p_rgh"] = f"fixedValue; value uniform {spec['pressure']}"
    else:
        # constrainPressure согласует поток коррекции с заданной нормальной скоростью.
        fields["p_rgh"] = "fixedFluxPressure"
        if kind == "velocity_inlet":
            fields["U"] = "fixedValue; value uniform " + velocity(spec["velocity"])
        elif kind == "flow_rate_inlet":
            # Без value OpenFOAM вычисляет входную скорость при чтении поля.
            fields["U"] = f"flowRateInletVelocity; volumetricFlowRate constant {spec['flow_rate']}"
        else:
            fields["U"] = {"slip": "slip", "no_slip": "noSlip"}[kind]
    if "alpha" in spec:
        fields["alpha.resin"] = f"fixedValue; value uniform {spec['alpha']}"
    return fields


def write_conditions(case, patches, report, initial, boundaries):
    check_patches(patches, boundaries)
    if not re.search(r"2 solution .*directions\s*\(1 1 0\)", report):
        raise ValueError("Расчёт должен быть двумерным в плоскости XY.")
    alpha = initial["alpha"]
    if isinstance(alpha, dict):
        alpha = zone_field(case / "constant/polyMesh", report, alpha)
    else:
        alpha = f"uniform {alpha}"
    pressure = ("1 -1 -2 0 0 0 0", f"uniform {initial['pressure']}")
    dimless = "0 0 0 0 0 0 0"
    fields = {
        "U": ("0 1 -1 0 0 0 0", "uniform " + velocity(initial["velocity"])),
        "p": pressure,
        "p_rgh": pressure,
        "alpha.resin": (dimless, alpha),
        "cure": (dimless, "uniform 0"),
    }
    entries = {name: patch_fields(boundaries[name]) for name in patches}
    for key, (dimensions, internal) in fields.items():
        rows = [f"    {name} {{ type {data[key]}; }}" for name, data in entries.items()]
        write_field(case, key, dimensions, internal, rows)
