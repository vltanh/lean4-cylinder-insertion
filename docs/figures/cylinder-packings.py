"""Draw the parallel ring and rational witness using NumPy and Matplotlib."""

from fractions import Fraction
from pathlib import Path
import runpy

import matplotlib
import numpy as np

matplotlib.use("Agg")

from matplotlib import pyplot as plt
from matplotlib.colors import to_rgb


HERE = Path(__file__).resolve().parent
BACKGROUND = "#f4f7fa"
BLUE = "#3187aa"
ORANGE = "#d68847"
HALF_LENGTH = 2.25


def regular_ring():
    angles = np.arange(8) * np.pi / 4
    return [((np.cos(a), np.sin(a), 0), (0, 0, 1)) for a in angles]


def camera_grid():
    azimuth, elevation = np.deg2rad((32, 34))
    right = np.array([-np.sin(azimuth), np.cos(azimuth), 0])
    camera = np.array([
        np.cos(elevation) * np.cos(azimuth),
        np.cos(elevation) * np.sin(azimuth),
        np.sin(elevation),
    ])
    up = np.cross(camera, right)
    coord = np.linspace(-3.4, 3.4, 660)
    x, y = np.meshgrid(coord, coord[::-1])
    origins = x[..., None] * right + y[..., None] * up
    light = camera - 0.45 * right + 0.7 * up
    return origins, camera, light / np.linalg.norm(light)


def cylinder_surface(origins, camera, foot, direction, radius):
    """Front surface of a finite display segment on an infinite cylinder."""
    offset = origins - (1 + radius) * np.asarray(foot, dtype=float)
    direction = np.asarray(direction, dtype=float)
    axial = offset @ direction
    axial_speed = camera @ direction
    radial = offset - axial[..., None] * direction
    radial_speed = camera - axial_speed * direction
    speed_sq = radial_speed @ radial_speed
    depth = np.full(axial.shape, -np.inf)
    normal = np.zeros_like(origins)

    if speed_sq > 1e-12:
        linear = radial @ radial_speed
        discriminant = linear**2 - speed_sq * (np.sum(radial**2, axis=-1) - radius**2)
        t = (-linear + np.sqrt(np.maximum(discriminant, 0))) / speed_sq
        visible = (discriminant >= 0) & (np.abs(axial + t * axial_speed) <= HALF_LENGTH)
        depth[visible] = t[visible]
        normal[visible] = (radial[visible] + t[visible, None] * radial_speed) / radius

    if abs(axial_speed) > 1e-12:
        sign = np.sign(axial_speed)
        t = (sign * HALF_LENGTH - axial) / axial_speed
        cap = radial + t[..., None] * radial_speed
        visible = (np.sum(cap**2, axis=-1) <= radius**2) & (t > depth)
        depth[visible] = t[visible]
        normal[visible] = sign * direction

    return depth, normal


def shade(normal, light, color):
    # The same diffuse light illuminates the ball and the cut cylinders.
    brightness = 0.46 + 0.54 * np.maximum(normal @ light, 0)
    base = np.asarray(to_rgb(color))
    return np.clip(brightness[..., None] * base + (1 - brightness[..., None]) * 0.08, 0, 1)


def render(axes, radius, colors):
    origins, camera, light = camera_grid()
    sphere_sq = 1 - np.sum(origins**2, axis=-1)
    sphere_depth = np.sqrt(np.maximum(sphere_sq, 0))
    sphere_normal = origins + sphere_depth[..., None] * camera
    layers = [(np.where(sphere_sq >= 0, sphere_depth, -np.inf),
               shade(sphere_normal, light, "#f7fcff"), 1.0)]

    for (foot, direction), color in zip(axes, colors, strict=True):
        depth, normal = cylinder_surface(origins, camera, foot, direction, radius)
        layers.append((depth, shade(normal, light, color), 0.61))

    # Composite front surfaces from farthest to nearest at each pixel.
    depths = np.stack([entry[0] for entry in layers], axis=-1)
    rgb = np.stack([entry[1] for entry in layers], axis=-2)
    alpha = np.array([entry[2] for entry in layers])
    image = np.broadcast_to(to_rgb(BACKGROUND), origins.shape).copy()
    for index in np.moveaxis(np.argsort(depths, axis=-1), -1, 0):
        visible = np.take_along_axis(depths, index[..., None], axis=-1)[..., 0] > -np.inf
        opacity = np.where(visible, alpha[index], 0)[..., None]
        color = np.take_along_axis(rgb, index[..., None, None], axis=-2)[..., 0, :]
        image = (1 - opacity) * image + opacity * color
    return image


def main():
    certificate = runpy.run_path(str(HERE.parents[1] / "research/eight-cylinder-expansion/verify_eight.py"))
    witness = [axis for seed in certificate["SEEDS"] for axis in certificate["orbit"](seed)]
    witness_radius = float(certificate["RADIUS"] + Fraction(1, 10**12))
    sine = np.sin(np.pi / 8)
    ring_radius = float(sine / (1 - sine))
    panels = [
        (regular_ring(), ring_radius, [BLUE] * 8, "Parallel ring", r"$r=0.61991\ldots$"),
        (witness, witness_radius, [BLUE] * 4 + [ORANGE] * 4, "Quaternion packing", r"$r>0.70667445568$"),
    ]

    fig = plt.figure(figsize=(10.8, 5.2), facecolor=BACKGROUND)
    for index, (axes, radius, colors, title, label) in enumerate(panels):
        center = 0.25 + 0.5 * index
        ax = fig.add_axes((center - 0.208, 0.22, 0.416, 0.75))
        ax.imshow(render(axes, radius, colors), interpolation="antialiased")
        ax.set_axis_off()
        fig.text(center, 0.137, title, ha="center", color="#172a3e",
                 fontsize=19, fontweight="bold")
        fig.text(center, 0.066, label, ha="center", color="#425c74", fontsize=17)

    fig.add_artist(plt.Line2D((0.5, 0.5), (0.13, 0.9), color="#d5e0e9",
                              linewidth=1, transform=fig.transFigure))
    fig.savefig(HERE / "cylinder-packings.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
