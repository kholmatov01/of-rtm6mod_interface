# Канал с входом на всю ширину. Путь задаётся относительно папки задачи.
MESH = "channel.msh"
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
        "K2": 1e-9,       # м² поперёк первой оси в плоскости XY
        "K3": 1e-9,       # м² по толщине
        "angle": 0,       # Градусы от +X к +Y
    },
}

# Давление абсолютное (Па), скорость фильтрации (м/с), расход (м³/с).
INITIAL = {"velocity": (0.0, 0.0), "pressure": 100000, "alpha": 0.0}
# Вариант входа: {"type": "velocity_inlet", "velocity": (0.01, 0.0), "alpha": 1.0}
BOUNDARIES = {
    "inlet": {"type": "pressure_inlet", "pressure": 200000, "alpha": 1.0},
    "outlet": {"type": "pressure_outlet", "pressure": 100000},
    "walls": {"type": "slip"},
    "sides": {"type": "empty"},
}

FLOW_MODEL = "Brinkman"  # Darcy / Brinkman
TIME = {
    "end_time": 0.20,       # с
    "delta_t": 1e-7,        # начальный шаг, с
    "adaptive": True,
    "max_delta_t": 0.001,   # с
    "max_co": 0.15,
    "max_alpha_co": 0.3,
}
OUTPUT = {"mode": "time", "interval": 0.01}  # каждые 0,01 с
STOP = {"full_value": 0.999, "min_grad_alpha": None}
PIMPLE = {
    "outer_correctors": 15,
    "correctors": 2,
    "momentum_predictor": False,
    "non_orthogonal_correctors": 0,
}
# Необязательные блоки. Здесь указаны значения по умолчанию.
VOF = {"alpha_correctors": 1, "alpha_subcycles": 1, "c_alpha": 1.0}
SOLVERS = {"pressure_tolerance": 1e-10, "pressure_max_iter": 1000}
