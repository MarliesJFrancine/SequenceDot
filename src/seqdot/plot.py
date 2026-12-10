import numpy as np

# Above this many matches, dots are drawn as one image instead of one
# marker each. Matplotlib is far slower at the latter.
RASTER_THRESHOLD = 20_000

DPI = 300


def _disk_offsets(point_size):
    """
    Pixel offsets covered by one "." marker of the given size.
    """

    # Marker diameter plus its outline (1 pt), converted to pixels.
    # Calibrated against what ax.scatter draws.
    radius = (0.5 * point_size ** 0.5 + 1.0) * DPI / 72 / 2
    r = int(radius)
    dy, dx = np.mgrid[-r:r + 1, -r:r + 1]
    inside = dx ** 2 + dy ** 2 <= radius ** 2

    return dx[inside], dy[inside]


def _rasterise(layers, width, height, length1, length2, point_size):
    """
    Turn matches into an RGBA image of the plot area.

    layers is a list of (x, y, colour); later layers are drawn on top.
    Row 0 of the image is the bottom of the plot.
    """

    from matplotlib.colors import to_rgba

    image = np.zeros((height, width, 4), dtype=np.uint8)
    dx, dy = _disk_offsets(point_size)

    for x, y, colour in layers:

        if len(x) == 0:
            continue

        column = np.minimum(
            (np.asarray(x) * (width / length1)).astype(np.int64), width - 1
        )
        row = np.clip(
            (np.asarray(y) * (height / length2)).astype(np.int64), 0, height - 1
        )

        # Many matches fall on the same pixel; draw each pixel once.
        used = np.zeros((height, width), dtype=bool)
        used[row, column] = True
        row, column = np.nonzero(used)

        covered = np.zeros_like(used)

        for ox, oy in zip(dx, dy):
            covered[
                np.clip(row + oy, 0, height - 1),
                np.clip(column + ox, 0, width - 1)
            ] = True

        image[covered] = [round(c * 255) for c in to_rgba(colour)]

    return image


def _plot_area(ax):
    """
    Return left, bottom, width and height of the plot area in pixels.
    """

    ax.apply_aspect()
    box = ax.get_window_extent()

    return (
        round(box.x0),
        round(box.y0),
        max(1, round(box.width)),
        max(1, round(box.height))
    )


def _save_png(fig, ax, raster, output_file):
    """
    Draw the figure once, paste large sets of dots straight into the
    pixels and write the PNG. Much faster than fig.savefig().
    """

    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from PIL import Image

    canvas = FigureCanvasAgg(fig)
    canvas.draw()
    renderer = canvas.get_renderer()
    pixels = np.asarray(canvas.buffer_rgba())

    if raster is not None:

        left, bottom, width, height = _plot_area(ax)
        image = raster(width, height)[::-1]
        top = pixels.shape[0] - bottom - height
        area = pixels[top:top + height, left:left + width]
        dots = image[..., 3] > 0
        area[dots] = image[dots]

        # Keep the frame and legend on top of the dots.
        for spine in ax.spines.values():
            spine.draw(renderer)

        if ax.get_legend() is not None:
            ax.get_legend().draw(renderer)

    # Crop to the content, like bbox_inches="tight".
    box = fig.get_tightbbox(renderer).padded(0.1)
    rows, columns = pixels.shape[:2]

    Image.fromarray(pixels).crop((
        max(0, int(box.x0 * DPI)),
        max(0, int(rows - box.y1 * DPI)),
        min(columns, int(box.x1 * DPI)),
        min(rows, int(rows - box.y0 * DPI))
    )).save(output_file, compress_level=1, dpi=(DPI, DPI))


def separate_strands(matches, length2, kmer):
    """
    Separate forward and reverse matches and transform reverse coordinates.
    """

    forward_x = []
    forward_y = []

    reverse_x = []
    reverse_y = []

    for x, y, strand in matches:

        if strand == "forward":
            forward_x.append(x)
            forward_y.append(y)

        elif strand == "reverse":
            reverse_x.append(x)
            reverse_y.append(length2 - y - kmer)

    return (
        forward_x,
        forward_y,
        reverse_x,
        reverse_y
    )


def create_dotplot(
    matches,
    length1,
    length2,
    kmer,
    strand="forward",
    name1="Sequence 1",
    name2="Sequence 2",
    output_file="dotplot.png",
    point_size=1
):
    """
    Create a dotplot from matching positions.

    Parameters
    ----------
    matches : list
        List of (x, y, strand) matching coordinates.

    length1 : int
        Length of first sequence.

    length2 : int
        Length of second sequence.

    name1 : str
        Name of first sequence.

    name2 : str
        Name of second sequence.

    output_file : str
        Output image filename.
    """

    forward_x, forward_y, reverse_x, reverse_y = separate_strands(
        matches,
        length2,
        kmer
    )

    create_dotplot_arrays(
        (forward_x, forward_y),
        (reverse_x, reverse_y),
        length1,
        length2,
        strand=strand,
        name1=name1,
        name2=name2,
        output_file=output_file,
        point_size=point_size
    )


def create_dotplot_arrays(
    forward,
    reverse,
    length1,
    length2,
    strand="forward",
    name1="Sequence 1",
    name2="Sequence 2",
    output_file="dotplot.png",
    point_size=1
):
    """
    Create a dotplot from (x, y) coordinate arrays for each strand.

    Reverse-complement coordinates must already refer to the original
    second sequence.
    """

    if point_size <= 0:
        raise ValueError("Point_size cannot be a negative value")

    # Imported here so that "--help" and "--version" start quickly.
    # Figure (rather than pyplot) avoids loading any interactive backend.
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D

    fig = Figure(
        figsize=(8, 8),
        dpi=DPI
    )

    ax = fig.subplots()

    layers = [(forward[0], forward[1], "steelblue", "Forward")]

    if strand in ("reverse", "both"):
        layers.append(
            (reverse[0], reverse[1], "darkorange", "Reverse complement")
        )

    raster = sum(len(layer[0]) for layer in layers) > RASTER_THRESHOLD

    if not raster:

        for x, y, colour, label in layers:
            ax.scatter(
                x,
                y,
                s=point_size,
                marker=".",
                color=colour,
                label=label
            )

    ax.ticklabel_format(
        style="plain"
    )

    ax.set_xlim(0, length1)
    ax.set_ylim(0, length2)

    ax.set_xlabel(name1)
    ax.set_ylabel(name2)

    ax.set_title(
        f"SequenceDot: {name1} vs {name2}"
    )

    ax.set_aspect("equal")

    if strand == "both":

        if raster:
            ax.legend(
                handles=[
                    Line2D([], [], marker=".", linestyle="", color=colour,
                           markersize=point_size ** 0.5, label=label)
                    for _, _, colour, label in layers
                ],
                loc="center right"
            )
        else:
            ax.legend()

    fig.tight_layout()

    draw_dots = None

    if raster:

        def draw_dots(width, height):
            return _rasterise(
                [layer[:3] for layer in layers],
                width,
                height,
                length1,
                length2,
                point_size
            )

    if str(output_file).lower().endswith(".png"):
        _save_png(fig, ax, draw_dots, output_file)
        return

    # PDF and SVG output
    if raster:

        _, _, width, height = _plot_area(ax)

        ax.imshow(
            draw_dots(width, height),
            extent=(0, length1, 0, length2),
            origin="lower",
            interpolation="nearest",
            aspect="equal",
            zorder=1
        )
        ax.set_xlim(0, length1)
        ax.set_ylim(0, length2)

    fig.savefig(
        output_file,
        dpi=DPI,
        bbox_inches="tight"
    )
