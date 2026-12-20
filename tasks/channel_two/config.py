"""Проверка двух последовательных участков по 15 мм. Все параметры тестовые."""

MESH = "channel_two.msh"
MESH_UNITS = "m"

# Тестовые свойства фаз при заданной температуре. rho в кг/м³, mu в Па·с.
RESIN = {"rho": 1000.0, "mu": 0.1}
AIR = {"rho": 1.18635, "mu": 1.8e-5}
# TEMPERATURE = 300.0  # К по умолчанию. Смена температуры не пересчитывает mu и rho.

# Угол от +X к +Y в градусах. Проницаемости в м².
# После поворота во второй зоне вдоль канала действует K2.
REINFORCEMENT = {
    "domain1": {"porosity": 0.4, "K1": 1e-9, "K2": 5e-10, "K3": 1e-9, "angle": 0},
    "domain2": {"porosity": 0.6, "K1": 1e-9, "K2": 5e-10, "K3": 1e-9, "angle": 90},
}

# Давление абсолютное (Па), скорость фильтрации (м/с), расход (м³/с).
INITIAL = {"velocity": (0.0, 0.0), "pressure": 100000, "alpha": 1.0}
# Для частичной пропитки: INITIAL["alpha"] = {"domain1": 1, "domain2": 0}
BOUNDARIES = {
    "inlet": {"type": "pressure_inlet", "pressure": 200000, "alpha": 1.0},
    "outlet": {"type": "pressure_outlet", "pressure": 100000},
    "walls": {"type": "slip"},
    "sides": {"type": "empty"},
}

FLOW_MODEL = "Darcy"
TIME = {"end_time": 0.001, "delta_t": 0.001, "adaptive": False}
OUTPUT = {"mode": "steps", "interval": 1}
STOP = {"full_value": None}  # Канал изначально заполнен
PIMPLE = {"outer_correctors": 150, "momentum_predictor": False}
SOLVERS = {"pressure_tolerance": 1e-12}
