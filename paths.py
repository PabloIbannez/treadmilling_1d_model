"""Where everything lives, relative to the root of the repository, so that no script builds paths of its own."""
import os

ROOT = os.path.dirname(os.path.abspath(__file__))
BINARY = os.path.join(ROOT, "treadmilling_1d")      # built by `make`
RAW = os.path.join(ROOT, "raw")                      # simulation output (several GB), not in git
DATA = os.path.join(ROOT, "data")                    # reduced data the figures are drawn from, in git
FIG4 = os.path.join(DATA, "fig4")                    # the sweep behind Fig. 4 of the paper
OUTPUT = os.path.join(ROOT, "output")                # figures and movies, not in git
PREVIEW = os.path.join(OUTPUT, "preview")            # PNG previews


def save(fig, name, dpi=300):
    """Write output/<name>.pdf and a PNG preview into output/preview/."""
    os.makedirs(OUTPUT, exist_ok=True)
    os.makedirs(PREVIEW, exist_ok=True)
    pdf = os.path.join(OUTPUT, name + ".pdf")
    fig.savefig(pdf, dpi=dpi)
    fig.savefig(os.path.join(PREVIEW, name + ".png"), dpi=dpi)
    print("wrote", pdf)
