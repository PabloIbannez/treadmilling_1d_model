"""Annotation helpers for figures drawn on top of rendered images (axes in image-pixel coordinates):
automatic label placement that avoids other labels, arrows, lines and (optionally) the rendered
spheres, and a final overlap check for the whole figure."""
import numpy as np
from matplotlib.patches import FancyArrowPatch
from matplotlib.text import Text


def _text_box_px(ax, t, rend, pad=3.0):
    """Bounding box of the text itself (not an annotation's leader) in the axes' image-pixel coords."""
    bb = Text.get_window_extent(t, rend)
    (x0, y0), (x1, y1) = ax.transData.inverted().transform([[bb.x0, bb.y0], [bb.x1, bb.y1]])
    return np.array([min(x0, x1) - pad, max(x0, x1) + pad, min(y0, y1) - pad, max(y0, y1) + pad])


def _on_image(im, box, bg, thresh=0.03):
    """Fraction test: does the box cover rendered content (anything not background)?"""
    x0, x1, y0, y1 = (int(np.clip(v, 0, lim - 1)) for v, lim in
                      zip(box, (im.shape[1], im.shape[1], im.shape[0], im.shape[0])))
    patch = im[y0:y1 + 1, x0:x1 + 1].astype(int)
    return patch.size > 0 and (np.abs(patch - bg).sum(axis=2) > 40).mean() > thresh


class Placer:
    """Keeps track of what is drawn in one axes (image-pixel coords) and places labels in free space."""

    def __init__(self, ax, image):
        self.ax, self.im = ax, image
        self.bg = image[2, 2].astype(int)
        self.rend = ax.figure.canvas.get_renderer()
        self.boxes, self.pts, self.owners = [], np.zeros((0, 2)), []

    # obstacles
    def segment(self, p0, p1, n=40, owner=None):
        p0, p1 = np.asarray(p0, float), np.asarray(p1, float)
        self.points(p0 + np.linspace(0, 1, n)[:, None] * (p1 - p0), owner)

    def points(self, pts, owner=None):
        pts = np.asarray(pts, float)
        self.pts = np.vstack([self.pts, pts])
        self.owners += [owner] * len(pts)

    def box(self, box):
        self.boxes.append(np.asarray(box, float))

    # placement
    def _free(self, box, allow_sphere, owner=None):
        H, W = self.im.shape[:2]
        if box[0] < 0 or box[2] < 0 or box[1] > W or box[3] > H:
            return False
        for b in self.boxes:
            if box[0] < b[1] and b[0] < box[1] and box[2] < b[3] and b[2] < box[3]:
                return False
        p = self.pts
        if owner is not None and len(p):  # a label may touch its own arrow / line
            p = p[np.array([o != owner for o in self.owners])]
        if len(p) and ((p[:, 0] > box[0]) & (p[:, 0] < box[1]) & (p[:, 1] > box[2]) & (p[:, 1] < box[3])).any():
            return False
        return allow_sphere or not _on_image(self.im, box, self.bg)

    def text(self, s, anchor, angles=None, dists=(0,), allow_sphere=False, owner=None, quiet=False, **kw):
        """Place `s` near `anchor` (pixel coords): try each distance, then each angle (degrees, 0 = right,
        90 = up in the image). The first free spot wins; otherwise the first candidate is kept and a
        warning printed. Returns the Text."""
        user_kw = dict(kw)
        kw = {"ha": "center", "va": "center", "zorder": 6, **kw}
        angles = [0] if angles is None else angles
        first = None
        for d in dists:
            for a in angles:
                u = np.array([np.cos(np.radians(a)), -np.sin(np.radians(a))])
                pos = np.asarray(anchor, float) + d * u
                kk = dict(kw)
                if d > 0 and "ha" not in user_kw:  # align the near edge of the text with the anchor direction
                    kk["ha"] = "left" if u[0] > 0.38 else "right" if u[0] < -0.38 else "center"
                if d > 0 and "va" not in user_kw:
                    kk["va"] = "top" if u[1] > 0.38 else "bottom" if u[1] < -0.38 else "center"
                t = self.ax.text(*pos, s, **kk)
                t.allow_sphere, t.owner = allow_sphere, owner
                box = _text_box_px(self.ax, t, self.rend)
                if self._free(box, allow_sphere, owner):
                    if first is not None:
                        first[0].remove()
                    self.box(box)
                    return t
                if first is None:
                    first = (t, box)
                else:
                    t.remove()
        if quiet:
            first[0].remove()
            return None
        print(f"WARNING no free spot for {s!r}")
        self.box(first[1])
        return first[0]


def check_overlaps(fig, images):
    """Report text/text, text/arrow-or-line and text/sphere overlaps. Returns the number of problems.
    `images` maps each image axes to its rendered image. Texts with .allow_sphere may cover spheres.
    An arrow or line with the same .owner as a text is that text's own and is not counted."""
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    items = [(ax, t) for ax in fig.axes for t in ax.texts if t.get_text().strip()]
    disp = []
    for ax, t in items:
        bb = Text.get_window_extent(t, rend)
        disp.append((bb.x0 - 1, bb.x1 + 1, bb.y0 - 1, bb.y1 + 1))
    name = lambda t: repr(t.get_text().replace("\n", " "))[:45]  # noqa: E731
    problems = []
    fb = fig.bbox
    for (ax, t), (x0, x1, y0, y1) in zip(items, disp):  # text must stay inside the figure
        if x0 < fb.x0 or x1 > fb.x1 or y0 < fb.y0 or y1 > fb.y1:
            problems.append(f"text {name(t)} is cut by the figure edge")
    for a in range(len(items)):
        for b in range(a + 1, len(items)):
            A, B = disp[a], disp[b]
            if A[0] < B[1] and B[0] < A[1] and A[2] < B[3] and B[2] < A[3]:
                problems.append(f"text {name(items[a][1])} overlaps text {name(items[b][1])}")
    curves = []
    for ax in fig.axes:
        for p in ax.patches:
            if isinstance(p, FancyArrowPatch):
                paths = p._get_path_in_displaycoord()
                paths = paths[0] if isinstance(paths, tuple) else paths
                paths = paths if isinstance(paths, list) else [paths]
                # flatten Bezier curves (control points of curved arrows are not on the curve)
                polys = [poly for q in paths for poly in q.to_polygons(closed_only=False)]
                pts = np.vstack([np.vstack([pg[k] + np.linspace(0, 1, 12)[:, None] * (pg[k + 1] - pg[k])
                                            for k in range(len(pg) - 1)]) for pg in polys if len(pg) > 1])
                curves.append((p, pts))
        for ln in ax.lines:
            if len(ln.get_xdata()) > 1:
                xy = np.c_[ln.get_xdata(), ln.get_ydata()]
                dense = np.vstack([xy[k] + np.linspace(0, 1, 30)[:, None] * (xy[k + 1] - xy[k])
                                   for k in range(len(xy) - 1)])
                curves.append((ln, ax.transData.transform(dense)))
    for (ax, t), (x0, x1, y0, y1) in zip(items, disp):
        for art, pts in curves:
            own = getattr(t, "owner", None)
            if getattr(t, "arrow_patch", None) is art or (own is not None and getattr(art, "owner", None) == own):
                continue
            if ((pts[:, 0] > x0) & (pts[:, 0] < x1) & (pts[:, 1] > y0) & (pts[:, 1] < y1)).any():
                problems.append(f"text {name(t)} overlaps a {type(art).__name__}")
                break
        im = images.get(ax)
        if im is not None and not getattr(t, "allow_sphere", False):
            if _on_image(im, _text_box_px(ax, t, rend, pad=0), im[2, 2].astype(int)):
                problems.append(f"text {name(t)} is drawn on top of the rendered image")
    # image axes must not overlap each other
    img_axes = [ax for ax in fig.axes if ax.images]
    for i in range(len(img_axes)):
        for j in range(i + 1, len(img_axes)):
            A, B = img_axes[i].get_position(), img_axes[j].get_position()
            if A.x0 < B.x1 - 1e-6 and B.x0 < A.x1 - 1e-6 and A.y0 < B.y1 - 1e-6 and B.y0 < A.y1 - 1e-6:
                problems.append(f"image panels {i} and {j} overlap")
    problems = list(dict.fromkeys(problems))
    for pr in problems:
        print("OVERLAP", pr)
    return len(problems)
