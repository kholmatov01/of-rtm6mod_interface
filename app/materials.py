"""Армирующие материалы и две несжимаемые фазы при постоянной температуре."""

import math
import re


def fluid_options(config):
    """Старые задачи без блока фаз по-прежнему готовят только сетку и армирование."""
    if not {"RESIN", "AIR", "TEMPERATURE"}.intersection(config):
        return None
    fluids = {}
    for key in ("RESIN", "AIR"):
        data = config.get(key)
        if not isinstance(data, dict) or set(data) != {"rho", "mu"}:
            raise ValueError(f"{key}: задайте rho (кг/м³) и mu (Па·с).")
        for prop, value in data.items():
            positive(f"{key}.{prop}", value)
        fluids[key.lower()] = data
    temperature = config.get("TEMPERATURE", 300.0)
    positive("TEMPERATURE (К)", temperature)
    fluids["temperature"] = temperature
    return fluids


def positive(name, value):
    if type(value) not in (int, float) or not math.isfinite(value) or value <= 0:
        raise ValueError(f"{name}: требуется положительное конечное число.")


def write_fluids(case, patches, fluids):
    constant = case / "constant"
    header = """FoamFile
{
    version 2.0;
    format ascii;
    class dictionary;
    object thermophysicalProperties;
}
"""
    (constant / "thermophysicalProperties").write_text(header + """
phases (resin air);
pMin [1 -1 -2 0 0 0 0] 0;
sigma [1 0 -2 0 0 0 0] 0;
""")
    # Вспомогательные параметры molWeight, Cp и Pr из проверенного случая Darcy.
    # Для неизотермической задачи потребуется отдельная характеристика веществ.
    for phase, weight, cp, pr in (("resin", 18.0, 4195, 2.289), ("air", 28.9, 1007, 0.7)):
        rho, mu = fluids[phase]["rho"], fluids[phase]["mu"]
        (constant / f"thermophysicalProperties.{phase}").write_text(header + f"""
thermoType
{{
    type heRhoThermo;
    mixture pureMixture;
    transport const;
    thermo hConst;
    equationOfState rhoConst;
    specie specie;
    energy sensibleInternalEnergy;
}}
mixture
{{
    specie {{ nMoles 1; molWeight {weight}; }}
    equationOfState {{ rho {rho}; }}
    thermodynamics {{ Cp {cp}; Hf 0; }}
    transport {{ mu {mu}; Pr {pr}; }}
}}
""")
        print(f"{phase}: rho = {rho} кг/м^3, mu = {mu} Па·с")
    t = fluids["temperature"]
    print(f"Температура {t} К. Вязкости и плотности постоянны.")
    for name in ("T", "T.resin", "T.air"):
        write_scalar(case, patches, name, f"uniform {t}", temperature=t)


def validate_material(materials):
    if not isinstance(materials, dict) or not materials:
        raise ValueError("В REINFORCEMENT укажите хотя бы одну объёмную зону.")
    for zone, data in materials.items():
        validate_zone(zone, data)


def validate_zone(zone, data):
    if not isinstance(zone, str) or not re.fullmatch(r"[a-zA-Z0-9_-]+", zone):
        raise ValueError(f"Недопустимое имя зоны: {zone!r}")
    required = {"porosity", "K1", "K2", "angle"}
    if not isinstance(data, dict) or not required <= data.keys():
        raise ValueError(f"{zone}: нужны porosity, K1, K2 и angle. K3 необязателен.")
    extra = data.keys() - required - {"K3"}
    if extra:
        raise ValueError(f"{zone}: неизвестные параметры {extra}")
    for key, value in data.items():
        if type(value) not in (int, float) or not math.isfinite(value):
            raise ValueError(f"{zone}: {key} должен быть конечным числом.")
        if key.startswith("K") and (value <= 0 or not math.isfinite(1.0 / value)):
            raise ValueError(f"{zone}: нужна положительная {key} в м² с конечным 1/{key}.")
    if not 0 < 1 - data["porosity"] < 1:
        raise ValueError(f"{zone}: пористость должна быть между 0 и 1.")


def material_axes(angle):
    theta = math.radians(angle % 360)
    c, s = math.cos(theta), math.sin(theta)
    c, s = (0.0 if abs(x) < 1e-15 else x for x in (c, s))
    return (c, s, 0), (-s or 0, c, 0)


def vector(values):
    return "(" + " ".join(f"{x:.16g}" for x in values) + ")"


def prepare_boundary(mesh, empty_patch):
    """Изменяем только копию сетки. У готового polyMesh тип empty может уже стоять."""
    path = mesh / "boundary"
    text = path.read_text()
    names = empty_patch if isinstance(empty_patch, list) else ([] if empty_patch is None else [empty_patch])
    for empty_patch in names:
        if not isinstance(empty_patch, str) or not empty_patch:
            raise ValueError("EMPTY_PATCH должен содержать имя границы по толщине.")
        pattern = (r"(?m)(^\s*" + re.escape(empty_patch)
                   + r"\s*\{[^{}]*?\btype\s+)(patch|wall|empty)\s*;")
        text, count = re.subn(pattern, r"\g<1>empty;", text)
        if count != 1:
            raise ValueError(f"Проверьте EMPTY_PATCH и тип границы {empty_patch}.")
    if names:
        path.write_text(text)
    patches = dict(re.findall(r"(?m)^\s*([^\s{}]+)\s*\{[^{}]*?\btype\s+(\w+)\s*;", text))
    if "empty" not in patches.values():
        raise ValueError("Задайте тип empty для передней и задней поверхностей.")
    return patches


def fiber_field(mesh, report, materials):
    fractions = {name: 1 - data["porosity"] for name, data in materials.items()}
    return zone_field(mesh, report, fractions)


def zone_field(mesh, report, zone_values):
    """Номера ячеек в cellZones могут чередоваться в произвольном порядке."""
    if not re.search(r"2 solution .*directions\s*\(1 1 0\)", report):
        raise ValueError("Нужна двумерная сетка в плоскости XY.")
    cells = int(re.search(r"\bcells:\s*(\d+)", report)[1])
    path = mesh / "cellZones"
    zones = path.read_text() if path.exists() else ""
    zones = re.sub(r"//[^\n]*|/\*.*?\*/", "", zones, flags=re.S)
    owners = [None] * cells
    for zone in zone_values:
        block = re.search(r"(?m)^\s*" + re.escape(zone) + r"\s*\{([^{}]*)\}", zones)
        if not block:
            raise ValueError(f"Зона {zone} отсутствует в constant/polyMesh/cellZones.")
        labels = re.search(r"\bcellLabels\s+(?:List<label>\s*)?(\d+)\s*\(([^()]*)\)", block[1])
        if not labels or not int(labels[1]) or len(labels[2].split()) != int(labels[1]):
            raise ValueError(f"{zone}: пустой или неверный список cellLabels.")
        for cell in map(int, labels[2].split()):
            if not 0 <= cell < cells:
                raise ValueError(f"{zone}: номер ячейки {cell} вне диапазона 0…{cells-1}.")
            if owners[cell] is not None:
                raise ValueError(f"Ячейка {cell} назначена дважды: {owners[cell]} и {zone}.")
            owners[cell] = zone
    if None in owners:
        raise ValueError(f"Без значения осталось {owners.count(None)} ячеек, первая — {owners.index(None)}.")
    fractions = {name: f"{value:.16g}" for name, value in zone_values.items()}
    if len(set(fractions.values())) == 1:
        return "uniform " + next(iter(fractions.values()))
    values = "\n".join(fractions[name] for name in owners)
    return f"nonuniform List<scalar>\n{cells}\n(\n{values}\n)"


def resistance_block(index, zone, data):
    k = (data["K1"], data["K2"], data.get("K3", data["K2"]))
    e1, e2 = material_axes(data["angle"])
    print(f"Зона {zone}, пористость {data['porosity']}, угол {data['angle']}°, K1 K2 K3 = {vector(k)} м²")
    if "K3" not in data:
        print("Для 2D принято вспомогательное K3 = K2. Оно может влиять на сходимость.")
    return f"""porosity{index}
{{
    type DarcyForchheimer;
    active yes;
    cellZone {zone};
    DarcyForchheimerCoeffs
    {{
        d d [0 -2 0 0 0 0 0] {vector(1 / x for x in k)};
        f f [0 -1 0 0 0 0 0] (0 0 0);
        coordinateSystem
        {{
            type cartesian;
            origin (0 0 0);
            coordinateRotation
            {{
                type axesRotation;
                e1 {vector(e1)};
                e2 {vector(e2)};
            }}
        }}
    }}
}}
"""


def write_material(case, materials, patches, report):
    validate_material(materials)
    field = fiber_field(case / "constant/polyMesh", report, materials)
    blocks = [resistance_block(i, name, data)
              for i, (name, data) in enumerate(materials.items(), 1)]
    (case / "constant/porosityProperties").write_text("""FoamFile
{
    version 2.0;
    format ascii;
    class dictionary;
    object porosityProperties;
}
""" + "\n".join(blocks))
    write_scalar(case, patches, "fiberVolFraction", field)


def write_scalar(case, patches, name, field, temperature=None):
    dimensions = "0 0 0 1 0 0 0" if temperature is not None else "0 0 0 0 0 0 0"
    boundaries = []
    for patch, kind in patches.items():
        if kind in ("wall", "patch"):
            kind = "zeroGradient"
            if name in ("T.resin", "T.air"):
                kind = f"calculated; value uniform {temperature}"
        elif kind not in ("empty", "symmetry", "symmetryPlane", "cyclic", "cyclicAMI"):
            raise ValueError(f"Для границы {patch} не предусмотрен тип {kind}.")
        boundaries.append(f"    {patch} {{ type {kind}; }}")
    write_field(case, name, dimensions, field, boundaries)


def write_field(case, name, dimensions, field, boundaries):
    (case / "0").mkdir(exist_ok=True)
    (case / "0" / name).write_text(f"""FoamFile
{{
    version 2.0;
    format ascii;
    class {"volVectorField" if name == "U" else "volScalarField"};
    object {name};
}}
dimensions [{dimensions}];
internalField {field};
boundaryField
{{
{chr(10).join(boundaries)}
}}
""")
