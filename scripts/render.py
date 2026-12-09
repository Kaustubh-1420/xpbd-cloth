"""Render a folder of OBJ frames (from the C++ demos) to a GIF and a still contact sheet.

Usage: .venv/bin/python scripts/render.py out/hang --gif out/hang.gif --sheet out/hang.png
"""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # render to files, no window
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter
from mpl_toolkits.mplot3d.art3d import Poly3DCollection


def read_obj(path: Path) -> tuple[np.ndarray, np.ndarray]:
    verts, faces = [], []
    for line in path.read_text().splitlines():
        if line.startswith("v "):
            verts.append([float(t) for t in line.split()[1:4]])
        elif line.startswith("f "):
            faces.append([int(t) - 1 for t in line.split()[1:4]])
    return np.asarray(verts), np.asarray(faces)


def setup_axes(ax, all_verts: np.ndarray) -> None:
    lo, hi = all_verts.min(axis=(0, 1)), all_verts.max(axis=(0, 1))
    centre, half = (lo + hi) / 2, (hi - lo).max() / 2 * 0.8
    # Our y is up; matplotlib's z is up. Plot (x, z, y).
    ax.set_xlim(centre[0] - half, centre[0] + half)
    ax.set_ylim(centre[2] - half, centre[2] + half)
    ax.set_zlim(centre[1] - half, centre[1] + half)
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=20, azim=-60)
    ax.set_axis_off()


BASE = np.array([0x25, 0x7D, 0xE0]) / 255  # cloth colour
LIGHT = np.array([0.4, 0.5, 0.75]) / np.linalg.norm([0.4, 0.5, 0.75])  # in plot coordinates


def draw(ax, verts: np.ndarray, faces: np.ndarray) -> None:
    tris = verts[faces][:, :, [0, 2, 1]]  # our y is up; matplotlib's z is up
    n = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0])
    n /= np.linalg.norm(n, axis=1, keepdims=True) + 1e-12
    shade = 0.35 + 0.65 * np.abs(n @ LIGHT)  # two-sided: cloth has no inside
    colors = np.clip(BASE[None, :] * shade[:, None] * 1.25, 0, 1)
    ax.add_collection3d(Poly3DCollection(tris, facecolors=colors, edgecolor="none"))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("frames", type=Path)
    ap.add_argument("--gif", type=Path)
    ap.add_argument("--sheet", type=Path)
    ap.add_argument("--fps", type=int, default=30)
    ap.add_argument("--every", type=int, default=2, help="use every Nth frame in the GIF")
    args = ap.parse_args()

    files = sorted(args.frames.glob("frame_*.obj"))
    data = [read_obj(f) for f in files]
    faces = data[0][1]
    all_verts = np.stack([v for v, _ in data])

    if args.sheet:
        picks = np.linspace(0, len(data) - 1, 4).astype(int)
        fig = plt.figure(figsize=(12, 3.4))
        for n, k in enumerate(picks):
            ax = fig.add_subplot(1, 4, n + 1, projection="3d")
            setup_axes(ax, all_verts)
            draw(ax, all_verts[k], faces)
            ax.set_title(f"frame {k}")
        fig.tight_layout()
        fig.savefig(args.sheet, dpi=110)
        plt.close(fig)
        print(f"wrote {args.sheet}")

    if args.gif:
        fig = plt.figure(figsize=(5.5, 5.5))
        ax = fig.add_subplot(projection="3d")
        indices = range(0, len(data), args.every)

        def update(k):
            ax.clear()
            setup_axes(ax, all_verts)
            draw(ax, all_verts[k], faces)

        anim = FuncAnimation(fig, update, frames=indices)
        anim.save(args.gif, writer=PillowWriter(fps=args.fps))
        plt.close(fig)
        crop_gif(args.gif)
        print(f"wrote {args.gif}")


def crop_gif(path: Path, pad: int = 12) -> None:
    """Crop every frame to the box the cloth covers over the whole animation."""
    from PIL import Image, ImageSequence

    with Image.open(path) as im:
        frames = [f.convert("RGB") for f in ImageSequence.Iterator(im)]
        duration = im.info.get("duration", 33)
    box = None
    for f in frames:
        b = Image.eval(f.convert("L"), lambda v: 255 if v < 245 else 0).getbbox()
        if b:
            box = b if box is None else (min(box[0], b[0]), min(box[1], b[1]),
                                         max(box[2], b[2]), max(box[3], b[3]))
    if box is None:
        return
    w, h = frames[0].size
    box = (max(box[0] - pad, 0), max(box[1] - pad, 0), min(box[2] + pad, w), min(box[3] + pad, h))
    cropped = [f.crop(box) for f in frames]
    # One shared 64-colour palette, no dithering: dithering re-noises every frame and
    # roughly doubles the file.
    palette = cropped[len(cropped) // 2].quantize(colors=64, method=Image.Quantize.MEDIANCUT)
    frames_q = [f.quantize(palette=palette, dither=Image.Dither.NONE) for f in cropped]
    frames_q[0].save(path, save_all=True, append_images=frames_q[1:], duration=duration,
                     loop=0, optimize=True)


if __name__ == "__main__":
    main()
