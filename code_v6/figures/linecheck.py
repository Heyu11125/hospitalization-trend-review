"""Test visible strokes against rendered label boxes."""
import numpy as np
from matplotlib.backends.backend_agg import RendererAgg
from matplotlib.backend_bases import RendererBase
from matplotlib.text import Text
from types import MethodType


def stroke_hits(fig, labels, dpi=600):
    """Render a separate stroke mask. Respect clipping, dashes and opaque fills."""
    original = fig.dpi
    try:
        fig.set_dpi(dpi)
        renderer = RendererAgg(*fig.bbox.size, dpi)
        draw = renderer.draw_path

        def path(gc, p, transform, rgbFace=None):
            context = renderer.new_gc()
            context.copy_properties(gc)
            context.set_hatch(None)
            edge = gc.get_rgb()
            visible = gc.get_linewidth() > 0 and (len(edge) < 4 or edge[3] > 0)
            if not visible:
                context.set_linewidth(0)
            context.set_foreground('black')
            face = None if rgbFace is None else (1, 1, 1, rgbFace[3])
            draw(context, p, transform, face)
            context.restore()

        renderer.draw_path = path
        # Route collections (including vlines/hlines) and tick strokes through path().
        renderer.draw_path_collection = MethodType(RendererBase.draw_path_collection, renderer)
        renderer.draw_markers = MethodType(RendererBase.draw_markers, renderer)
        renderer.draw_text = lambda *args, **kwargs: None
        fig.draw(renderer)
        mask = np.asarray(renderer.buffer_rgba())[::-1, :, 0]
        hits = []
        for text in labels:
            # Annotation.get_window_extent includes the leader. Only test its text.
            box = Text.get_window_extent(text, renderer)
            x0, y0, x1, y1 = np.ceil(box.extents - .5).astype(int).clip(min=0)
            area = mask[y0:y1, x0:x1]
            # A pixel centre inside the unpadded box must have stroke coverage.
            if np.any(area < 255):
                hits.append((text.get_text(), int(np.sum(area < 255))))
        return hits
    finally:
        fig.set_dpi(original)
