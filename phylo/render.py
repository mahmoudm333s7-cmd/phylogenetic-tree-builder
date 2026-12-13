"""Draw a tree as a PNG image."""

import matplotlib

matplotlib.use("Agg")  # draw to a file, never open a window

import matplotlib.pyplot as plt
from Bio.Phylo import draw


def draw_tree(tree, path, title=None):
    """Save a rectangular phylogram of `tree` to `path` (PNG)."""
    tips = len(tree.get_terminals())
    figure = plt.figure(figsize=(9, max(3.0, 0.32 * tips)))
    axes = figure.add_subplot(1, 1, 1)
    draw(tree, axes=axes, do_show=False, show_confidence=False)
    axes.set_xlabel("branch length (substitutions per site)")
    if title:
        axes.set_title(title)
    figure.tight_layout()
    figure.savefig(path, dpi=150)
    plt.close(figure)
    return path
