import glob
from dataclasses import dataclass
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from matplotlib.animation import FuncAnimation

@dataclass
class Frame:
    step: int
    energy: float
    vertices: list   # [(x, y, fixed), ...]
    cells: list      # [[i0, i1, ...], ...]

def read_frame(path):
    with open(path, "r") as f:
        lines = [line.strip() for line in f if line.strip()]

    step = 0
    energy = 0.0
    vertices = []
    cells = []

    i = 0
    while i < len(lines):
        parts = lines[i].split()
        tag = parts[0]

        if tag == "step":
            step = int(parts[1])
        elif tag == "energy":
            energy = float(parts[1])
        elif tag == "nverts":
            nverts = int(parts[1])
            for _ in range(nverts):
                i += 1
                p = lines[i].split()
                assert p[0] == "v"
                x = float(p[1])
                y = float(p[2])
                fixed = bool(int(p[3]))
                vertices.append((x, y, fixed))
        elif tag == "ncells":
            ncells = int(parts[1])
            for _ in range(ncells):
                i += 1
                p = lines[i].split()
                assert p[0] == "c"
                n = int(p[1])
                idx = list(map(int, p[2:2+n]))
                cells.append(idx)
        i += 1

    return Frame(step=step, energy=energy, vertices=vertices, cells=cells)

files = sorted(glob.glob("frame_*.vmodel"))
frames = [read_frame(f) for f in files]

fig, ax = plt.subplots()

def draw_frame(frame):
    ax.clear()

    xs = [v[0] for v in frame.vertices]
    ys = [v[1] for v in frame.vertices]
    if xs and ys:
        pad = 0.2
        ax.set_xlim(min(xs) - pad, max(xs) + pad)
        ax.set_ylim(min(ys) - pad, max(ys) + pad)

    ax.set_aspect("equal")
    ax.set_title(f"step={frame.step}, energy={frame.energy:.6g}")

    #print(frame.step)
    for cell in frame.cells:
        pts = [(frame.vertices[i][0], frame.vertices[i][1]) for i in cell]
        #print(pts)
        if len(pts) >= 3:
            poly = Polygon(pts, closed=True, fill=True, linewidth=1.0)
            ax.add_patch(poly)

    # optional: show vertices
    ax.plot(xs, ys, "r.", markersize=10)

def update(k):
    draw_frame(frames[k])

ani = FuncAnimation(fig, update, frames=len(frames), interval=2000, repeat=True)
plt.show()
