"""Просмотр сохранённой пропитки в Windows. Запуск из IDE или python app/view.py --task channel."""

import argparse
from dataclasses import dataclass
from pathlib import Path
import re
import sys

try:
    import numpy as np
    import matplotlib as mpl
    from matplotlib.collections import PolyCollection
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.tri import Triangulation
    from matplotlib.widgets import Button, Slider
except ImportError as error:
    raise SystemExit("Для просмотра установите зависимости: python -m pip install numpy matplotlib") from error


TASK = "lcm_brinkman_predictor"
TASKS = Path(__file__).resolve().parents[1] / "tasks"
SPEEDS = (0.25, 0.5, 1, 2, 5)
FRAME_MS = 500  # 1× — два сохранённых состояния в секунду


def foam_text(path):
    text = path.read_text(encoding="utf-8", errors="replace")
    text = re.sub(r"//[^\n]*|/\*.*?\*/", "", text, flags=re.S)
    if re.search(r"\bformat\s+binary\b", text):
        raise ValueError(f"{path}: нужен формат OpenFOAM ASCII.")
    return text


def foam_list(path):
    match = re.search(r"\}\s*(\d+)\s*\((.*)\)\s*$", foam_text(path), re.S)
    if not match:
        raise ValueError(f"Не удалось прочитать список OpenFOAM в {path}.")
    return int(match[1]), match[2]


def scalar_field(path, count):
    field = re.search(r"\binternalField\s+([^;]+);", foam_text(path))
    if not field:
        raise ValueError(f"Отсутствует internalField в {path}.")
    uniform = re.fullmatch(r"uniform\s+(\S+)", field[1].strip())
    if uniform:
        values = np.full(count, float(uniform[1]))
    else:
        data = re.fullmatch(r"nonuniform\s+List<scalar>\s*(\d+)\s*\(([^()]*)\)", field[1].strip())
        if not data or int(data[1]) != count:
            raise ValueError(f"{path}: ожидалось {count} значений internalField.")
        values = np.array(data[2].split(), dtype=float)
    if len(values) != count or not np.isfinite(values).all():
        raise ValueError(f"{path}: проверьте число и значения элементов поля.")
    return values


def read_surface(mesh):
    """По одной грани на ячейку с нижней XY-поверхности. Порядок задаёт owner."""
    npoints, data = foam_list(mesh / "points")
    xyz = np.array(data.replace("(", " ").replace(")", " ").split(), dtype=float)
    if xyz.size != 3 * npoints or not npoints or not np.isfinite(xyz).all():
        raise ValueError("Некорректные координаты polyMesh/points.")
    xyz = xyz.reshape(-1, 3) * 1000  # м → мм
    z = xyz[:, 2]
    dz = np.ptp(z)
    if dz <= 0 or np.any(np.minimum(z - z.min(), z.max() - z) > dz * 1e-7):
        raise ValueError("Ожидается один слой ячеек постоянной толщины в плоскости XY.")

    nfaces, data = foam_list(mesh / "faces")
    faces = re.findall(r"(\d+)\s*\(([^()]*)\)", data)
    nowners, data = foam_list(mesh / "owner")
    owners = np.array(data.split(), dtype=int)
    if not nfaces or not nfaces == len(faces) == nowners == len(owners) or owners.min() < 0:
        raise ValueError("Несогласованные списки faces и owner.")
    count = int(owners.max()) + 1
    if count > nfaces:
        raise ValueError("Неверные номера ячеек в owner.")
    cells = [None] * count
    top = np.zeros(count, dtype=bool)
    _, boundary = foam_list(mesh / "boundary")
    lower = z < z.min() + dz / 2
    for block in re.findall(r"\{([^{}]*)\}", boundary):
        if not re.search(r"\btype\s+empty\s*;", block):
            continue
        start = re.search(r"\bstartFace\s+(\d+)", block)
        size = re.search(r"\bnFaces\s+(\d+)", block)
        if not start or not size or int(start[1]) + int(size[1]) > nfaces:
            raise ValueError("Неверный диапазон граней empty.")
        for face in range(int(start[1]), int(start[1]) + int(size[1])):
            cell = owners[face]
            n, labels = faces[face]
            ids = np.array(labels.split(), dtype=int)
            if len(ids) != int(n) or len(ids) < 3 or ids.min() < 0 or ids.max() >= npoints:
                raise ValueError(f"Некорректная грань {face}.")
            if lower[ids].all() and cells[cell] is None:
                cells[cell] = ids
            elif not lower[ids].any() and not top[cell]:
                top[cell] = True
            else:
                raise ValueError(f"Проверьте границы empty у ячейки {cell}.")
    if any(c is None for c in cells) or not top.all():
        raise ValueError("Нужны две грани empty для каждой ячейки двумерной сетки.")
    # Номера узлов верхней и нижней плоскостей могут чередоваться.
    numbering = np.cumsum(lower) - 1
    return xyz[lower, :2], [numbering[c] for c in cells]


def rectangular_grid(xy, cells):
    """Распознать полную прямоугольную сетку без вырезов и упорядочить ячейки."""
    x, y = map(np.unique, xy.T)
    if (len(x) - 1) * (len(y) - 1) != len(cells) or any(len(c) != 4 for c in cells):
        return None
    corners = xy[np.asarray(cells)]
    ix = np.searchsorted(x, corners[:, :, 0])
    iy = np.searchsorted(y, corners[:, :, 1])
    i, j = ix.min(axis=1), iy.min(axis=1)
    # В каждой ячейке нужны все четыре угла соседних интервалов X и Y.
    if np.any(np.ptp(ix, axis=1) != 1) or np.any(np.ptp(iy, axis=1) != 1):
        return None
    codes = (ix - i[:, None]) + 2 * (iy - j[:, None])
    if np.any(np.sort(codes, axis=1) != np.arange(4)):
        return None
    indices = j * (len(x) - 1) + i
    if len(np.unique(indices)) != len(cells):
        return None

    def coordinates(axis):
        return np.r_[axis[0], (axis[1:] + axis[:-1]) / 2, axis[-1]]

    return coordinates(x), coordinates(y), np.argsort(indices)


class Surface:
    """Геометрия заливки и пространственная интерполяция для изолинии α = 0,5."""

    def __init__(self, xy, cells, porosity):
        self.polygons = [xy[c] for c in cells]
        self.grid = rectangular_grid(xy, cells)
        self.areas = []
        centers = []
        triangles = []
        for i, ids in enumerate(cells):
            p = self.polygons[i]
            # Центр площади по формуле Гаусса, со сдвигом к первой вершине.
            a = p - p[0]
            b = np.roll(a, -1, axis=0)
            cross = a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]
            area2 = cross.sum()
            if area2 == 0:
                raise ValueError(f"Нулевая площадь ячейки {i}.")
            centers.append(p[0] + cross @ (a + b) / (3 * area2))
            self.areas.append(abs(area2) / 2)
            if self.grid is None:
                if area2 < 0:
                    ids = ids[::-1]
                triangles.extend((len(xy) + i, j, k) for j, k in zip(ids, np.roll(ids, -1)))

        self.centers = np.array(centers)
        self.areas = np.array(self.areas)
        if not np.all((porosity > 0) & (porosity <= 1)):
            raise ValueError("Проверьте долю волокон в 0/fiberVolFraction.")
        self.weights = self.areas * porosity
        self.weights /= self.weights.sum()

        # На прямоугольной сетке интерполируем прямо между центрами.
        # Разбиение каждой ячейки веером здесь даёт ложную волнистость
        # плоского фронта при нелинейном профиле α вдоль канала.
        if self.grid is not None:
            return

        points = np.vstack([xy, self.centers])
        self.tri = Triangulation(*points.T, triangles=triangles)
        center, vertex, other = self.tri.triangles.T
        u, v = points[vertex] - points[center], points[other] - points[center]
        if np.any(u[:, 0] * v[:, 1] <= u[:, 1] * v[:, 0]):
            raise ValueError("Не удалось разбить ячейку на треугольники вокруг центра.")
        self.vertex = vertex
        self.cell = center - len(xy)
        # Вклад прилегающих ячеек в узел обратно пропорционален расстоянию.
        inv = 1 / np.linalg.norm(u, axis=1)
        self.coeff = inv / np.bincount(vertex, weights=inv)[vertex]
        self.npoints = len(xy)

    def filling(self, alpha):
        return 100 * (alpha @ self.weights)

    def contour(self, ax, alpha):
        if not alpha.min() < .5 < alpha.max():
            return None
        style = dict(levels=[.5], colors=[ORANGE], linewidths=2)
        if self.grid is not None:
            x, y, order = self.grid
            values = alpha[order].reshape(len(y) - 2, len(x) - 2)
            return ax.contour(x, y, np.pad(values, 1, mode="edge"), **style)
        nodes = np.bincount(self.vertex, weights=self.coeff * alpha[self.cell],
                            minlength=self.npoints)
        return ax.tricontour(self.tri, np.concatenate([nodes, alpha]), **style)


def read_log(path):
    steps = 0
    end = cpu = None
    if path.is_file():
        with path.open(encoding="utf-8", errors="replace") as log:
            for line in log:
                if match := re.match(r"^Time = (\S+)", line):
                    steps += 1
                    end = float(match[1])
                elif match := re.match(r"^ExecutionTime = (\S+)", line):
                    cpu = float(match[1])
    return steps or None, end, cpu


@dataclass
class Results:
    name: str
    surface: Surface
    frames: list
    model: str
    steps: int | None
    end: float | None
    cpu: float | None

    @classmethod
    def load(cls, folder):
        if not folder.is_dir():
            raise ValueError(f"Нет папки {folder}. Сначала выполните расчёт в режиме solve.")
        frames = sorted((float(d.name), d / "alpha.resin") for d in folder.iterdir()
                        if d.is_dir() and re.fullmatch(r"(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?", d.name))
        if len(frames) < 2:
            raise ValueError("Нет записанных шагов. Проверьте режим solve и интервал записи OUTPUT.")
        for t, path in frames:
            if not np.isfinite(t) or not path.is_file():
                raise ValueError(f"Неполный кадр. Проверьте {path}.")
        xy, cells = read_surface(folder / "constant/polyMesh")
        fiber = scalar_field(folder / "0/fiberVolFraction", len(cells))
        surface = Surface(xy, cells, 1 - fiber)
        model = re.search(r"\bflowModel\s+(\w+)\s*;", foam_text(folder / "system/fvSolution"))
        return cls(folder.parent.name, surface, frames, model[1] if model else "—",
                   *read_log(folder / "log.RTMFoam"))

    def alpha(self, index):
        return scalar_field(self.frames[index][1], len(self.surface.areas))


INK = "#162e44"
MUTED = "#49657a"
BLUE = "#075aa0"
ORANGE = "#e65214"
PALE = "#e7eff5"


def seconds(value):
    return "—" if value is None else f"{value:.8g} с"


class Viewer:
    def __init__(self, fig, results):
        self.fig = fig
        self.results = results
        self.index = 0
        self.last = len(results.frames) - 1
        self.playing = False
        self.speed = SPEEDS.index(1)
        self.front = None
        self.buttons = []
        self.timer = fig.canvas.new_timer(interval=FRAME_MS)
        self.timer.add_callback(self.advance)
        fig.canvas.mpl_connect("close_event", lambda event: self.timer.stop())
        fig.set_facecolor("#f8fafc")

        def label(x, y, text, size=10, color=INK, **options):
            return fig.text(x, y, text, fontsize=size, color=color, va="center", **options)

        label(.055, .93, "Фронт пропитки", 19, weight="bold")
        label(.945, .93, f"{results.name}   /   {results.model}", 13, BLUE, ha="right")
        for y in (.87, .245):
            fig.add_artist(mpl.lines.Line2D([.055, .945], [y, y], color="#d3dfe9", lw=1))
        label(.77, .804, "Время процесса", color=MUTED)
        self.time = label(.77, .75, "", 17, weight="bold")
        label(.77, .667, "Заполнение пор", color=MUTED)
        self.fill = label(.77, .612, "", 19, BLUE, weight="bold")
        for row, (title, value) in enumerate((
            ("Ячеек", len(results.surface.areas)),
            ("Шагов", results.steps or "—"),
            ("Кадров", self.last + 1),
            ("Конец расчёта", seconds(results.end)),
            ("Время CPU", seconds(results.cpu)),
        )):
            y = .514 - .053 * row
            label(.77, y, title, color=MUTED)
            label(.95, y, str(value), ha="right")

        self.ax = fig.add_axes([.082, .33, .63, .395], aspect="equal")
        self.ax.set(xlabel="X, мм", ylabel="Y, мм")
        self.ax.tick_params(colors=MUTED, labelsize=9)
        for spine in self.ax.spines.values():
            spine.set_color("#8da6ba")
        cmap = LinearSegmentedColormap.from_list("resin", ["#edf3f7", "#7ac7eb", BLUE])
        self.field = PolyCollection(results.surface.polygons, cmap=cmap, clim=(0, 1),
                                    antialiased=False, edgecolors="none")
        self.ax.add_collection(self.field)
        self.ax.margins(0)
        self.ax.autoscale_view()
        self.ax.set_autoscale_on(False)
        label(.082, .8, "Воздух", color=MUTED)
        bar = fig.colorbar(self.field, cax=fig.add_axes([.16, .792, .175, .016]),
                           orientation="horizontal", ticks=[])
        bar.outline.set_visible(False)
        label(.35, .8, "Смола", color=MUTED)
        fig.add_artist(mpl.lines.Line2D([.515, .55], [.8, .8], color=ORANGE, lw=2.2))
        label(.562, .8, "Фронт  α = 0,5", color=MUTED)

        self.counter = label(.945, .18, "", 11, ha="right")
        self.slider = Slider(fig.add_axes([.06, .16, .695, .04]), "", 0, self.last,
                             valinit=0, valstep=1, color=BLUE, track_color="#d3dfe9",
                             initcolor="none", handle_style={"facecolor": BLUE})
        self.slider.valtext.set_visible(False)
        self.slider.on_changed(self.render)
        self.slider.ax.set_navigate(False)
        fig.canvas.mpl_connect("button_press_event", self.slider_press)

        def button(x, width, title, callback, primary=False):
            ax = fig.add_axes([x, .045, width, .072])
            btn = Button(ax, title, color=BLUE if primary else PALE,
                         hovercolor="#08497c" if primary else "#d7e5f0")
            ax.set_navigate(False)
            for edge in ax.spines.values():
                edge.set_visible(False)
            btn.label.set(color="white" if primary else INK, fontsize=11)
            btn.on_clicked(lambda event: callback())
            self.buttons.append(btn)
            return btn

        button(.055, .14, "В начало", lambda: self.seek(0))
        button(.207, .14, "Назад", lambda: self.seek(self.index - 1))
        self.play = button(.359, .17, "Пуск", self.toggle, primary=True)
        button(.541, .14, "Вперёд", lambda: self.seek(self.index + 1))
        self.rate = button(.755, .19, "Скорость   1×", self.change_speed)
        self.render(0)

    def render(self, index):
        index = int(index)
        surface = self.results.surface
        try:
            alpha = self.results.alpha(index)
        except (ValueError, OSError) as exc:
            self.pause()
            self.slider.eventson = False
            self.slider.set_val(self.index)
            self.slider.eventson = True
            self.counter.set(text="Ошибка чтения кадра", color=ORANGE)
            print(f"Кадр {index + 1}: {exc}", file=sys.stderr)
            self.fig.canvas.draw_idle()
            return
        self.index = index
        self.field.set_array(alpha)
        if self.front is not None:
            self.front.remove()
        self.front = surface.contour(self.ax, alpha)
        self.time.set_text(seconds(self.results.frames[index][0]))
        self.fill.set_text(f"{surface.filling(alpha):.2f} %")
        self.counter.set(text=f"Кадр  {index + 1}  /  {self.last + 1}", color=INK)
        if index == self.last:
            self.pause()
        self.fig.canvas.draw_idle()

    def slider_press(self, event):
        if event.inaxes == self.slider.ax:
            self.pause()
            self.fig.canvas.draw_idle()

    def pause(self):
        self.timer.stop()
        self.playing = False
        self.play.label.set_text("Пуск")

    def seek(self, index):
        self.pause()
        self.slider.set_val(min(self.last, max(0, index)))

    def toggle(self):
        if self.playing:
            self.pause()
        else:
            if self.index == self.last:
                self.seek(0)
                if self.index != 0:
                    return
            self.playing = True
            self.play.label.set_text("Пауза")
            self.timer.start()
        self.fig.canvas.draw_idle()

    def advance(self):
        if self.playing:
            self.slider.set_val(self.index + 1)

    def change_speed(self):
        self.speed = (self.speed + 1) % len(SPEEDS)
        rate = SPEEDS[self.speed]
        self.timer.interval = round(FRAME_MS / rate)
        self.rate.label.set_text(f"Скорость   {rate:g}×")
        self.fig.canvas.draw_idle()


def main():
    parser = argparse.ArgumentParser(description="Анимация фронта пропитки RTMFoam")
    parser.add_argument("--task", default=TASK, help="имя папки в tasks")
    args = parser.parse_args()
    task = (TASKS / args.task).resolve()
    if task.parent != TASKS or not task.is_dir():
        parser.error(f"В tasks нет задачи {args.task!r}.")
    results = Results.load(task / "results")
    mpl.use("TkAgg")
    from matplotlib import pyplot as plt
    with mpl.rc_context({"toolbar": "None"}):
        fig = plt.figure(figsize=(11, 7), dpi=100)
        fig.canvas.manager.set_window_title(f"RTM  ·  {results.name}")
        viewer = Viewer(fig, results)  # Сохраняем обработчики кнопок до закрытия окна.
        plt.show()


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, ImportError) as error:
        raise SystemExit(f"Ошибка просмотра: {error}")
