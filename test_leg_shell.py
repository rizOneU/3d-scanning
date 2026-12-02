"""Checks against an independently defined cylinder; run with unittest."""
import tempfile
from pathlib import Path
import unittest
from unittest.mock import patch
import numpy as np
import leg_shell as ls


class ReconstructionChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # Analytic tube: radius 35 mm, length 200 mm, with a small missing marker patch.
        t, angle = np.meshgrid(np.linspace(-100, 100, 121),
                               np.linspace(-np.pi, np.pi, 120, endpoint=False), indexing='ij')
        p = np.column_stack([t.ravel(), 35*np.cos(angle.ravel()), 35*np.sin(angle.ravel())])
        keep = ~((abs(p[:, 0]) < 4) & (p[:, 1] > 34))
        cls.points = p[keep]
        cls.fit = ls.SurfaceFit(cls.points, ls.Settings(mesh_angular_samples=96,
                                                       mesh_length_samples=101))

    def test_radius_gap_and_two_open_cuts(self):
        fit = self.fit
        args = ls.arguments(['dummy.asc', '--cut-start', '30', '--cut-end', '50'])
        cuts = ls.choose_trim(args, fit)
        self.assertAlmostEqual(cuts[1]-cuts[0], 120.)
        with tempfile.TemporaryDirectory() as d:
            surface = ls.build_cad(fit, cuts, Path(d), 'Cylinder')
            v, f = ls.sample_cad(surface, fit, cuts)
            q = (v-fit.center) @ fit.axes.T
            # Compare reconstructed geometry to known geometry, including the absent marker patch.
            self.assertLess(float(np.max(abs(np.linalg.norm(v[:, 1:], axis=1)-35))), .1)
            self.assertLess(abs(float(np.ptp(q[:, 0]))-120.), .01)
            grid = q.reshape(101, 96, 3)
            self.assertLess(float(np.ptp(grid[0, :, 0])), .01)
            self.assertLess(float(np.ptp(grid[-1, :, 0])), .01)
            metrics = ls.topology_checks(v, f)
            self.assertEqual(metrics['boundary_loops'], 2)
            self.assertEqual(metrics['nonmanifold_edges'], 0)
            ls.write_meshes(v, f, Path(d), 'Cylinder')
            self.assertEqual((Path(d)/'Cylinder.stl').stat().st_size, 84+50*len(f))
            back, _ = ls.load_points(Path(d)/'Cylinder.ply')
            self.assertTrue(np.allclose(back, v, atol=1e-5))

    def test_invalid_cut_intervals_are_rejected(self):
        for options in [('--cut-start', '150', '--cut-end', '100'),
                        ('--keep-length', '250'), ('--trim-fractions', '.8', '.2'),
                        ('--cut-start', '-10')]:
            with self.subTest(options=options), self.assertRaises(ValueError):
                ls.choose_trim(ls.arguments(['dummy.asc', *options]), self.fit)

    def test_ascii_scale_and_nonfinite_filter(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d)/'test.asc'
            data = np.column_stack([self.points/1000., np.ones((len(self.points), 3))])
            data = np.vstack([data, [np.nan, 0, 0, 0, 0, 0]])
            np.savetxt(path, data)
            points, rows = ls.load_points(path, scale=1000.)
            self.assertEqual(rows, len(self.points)+1)
            self.assertTrue(np.allclose(points, self.points))

    def test_preview_controls_select_independent_offsets(self):
        # Exercise actual Matplotlib slider/button events with a headless canvas.
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from matplotlib.backend_bases import MouseEvent

        def click(fig, ax, fraction):
            rect = ax.get_window_extent()
            x, y = rect.x0+fraction*rect.width, (rect.y0+rect.y1)/2
            for name in ('button_press_event', 'button_release_event'):
                fig.canvas.callbacks.process(name, MouseEvent(name, fig.canvas, x, y, button=1))

        def operate(**kwargs):
            fig = plt.gcf()
            fig.canvas.draw()
            click(fig, fig.axes[1], .30)  # 60 mm from end A
            click(fig, fig.axes[2], .20)  # 40 mm from end B
            click(fig, fig.axes[3], .50)  # Export button

        with patch('matplotlib.use'), patch('matplotlib.pyplot.show', side_effect=operate):
            cut = ls.interactive_trim(self.fit)
        lo, hi = self.fit.t_range
        self.assertAlmostEqual(cut[0]-lo, 60., places=5)
        self.assertAlmostEqual(hi-cut[1], 40., places=5)


if __name__ == '__main__':
    unittest.main(verbosity=2)
