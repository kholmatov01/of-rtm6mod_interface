# Канал с входом шириной 4 мм. Путь задаётся относительно папки задачи.
MESH = "channel_small.msh"
MESH_UNITS = "m"  # "m" или "mm"

# Тестовые свойства фаз при заданной температуре. rho в кг/м³, mu в Па·с.
RESIN = {"rho": 1000.0, "mu": 0.1}
AIR = {"rho": 1.18635, "mu": 1.8e-5}
# TEMPERATURE = 300.0  # К по умолчанию. Смена температуры не пересчитывает mu и rho.

# Пример для проверки оболочки. Зона должна занимать всю сетку.
REINFORCEMENT = {
    "domain": {
        "porosity": 0.5,  # Доля пор
        "K1": 1e-9,       # м² вдоль первой главной оси
        "K2": 1e-10,      # м² поперёк первой оси в плоскости XY
        # "K3": 1e-10,    # Если пропустить, в 2D принимается K3 = K2
        "angle": 45,       # Градусы от +X к +Y
    },
}

# Давление абсолютное (Па), скорость фильтрации (м/с), расход (м³/с).
INITIAL = {"velocity": (0.0, 0.0), "pressure": 100000, "alpha": 0.0}
# Вариант входа: {"type": "velocity_inlet", "velocity": (0.01, 0.0), "alpha": 1.0}
BOUNDARIES = {
    "inlet": {"type": "flow_rate_inlet", "flow_rate": 4e-8, "alpha": 1.0},
    "outlet": {"type": "pressure_outlet", "pressure": 100000},
    "walls": {"type": "slip"},
    "sides": {"type": "empty"},
}

FLOW_MODEL = "Darcy"
# Короткий тест узкого входа, время в секундах
TIME = {"end_time": 0.001, "delta_t": 0.0001, "adaptive": False}
OUTPUT = {"mode": "steps", "interval": 5}
STOP = {"full_value": 0.999}
PIMPLE = {"outer_correctors": 15, "momentum_predictor": False}
