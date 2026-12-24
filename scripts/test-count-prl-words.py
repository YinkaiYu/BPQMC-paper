"""Regression and unit tests for count-prl-words.py."""
import importlib.util
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

spec = importlib.util.spec_from_file_location('counter', Path(__file__).with_name('count-prl-words.py'))
counter = importlib.util.module_from_spec(spec)
spec.loader.exec_module(counter)


def _make_minimal_pdf(width: int, height: int) -> bytes:
    objs = [
        b'1 0 obj << /Type /Catalog /Pages 2 0 R >> endobj\n',
        b'2 0 obj << /Type /Pages /Kids [3 0 R] /Count 1 >> endobj\n',
        f'3 0 obj << /Type /Page /Parent 2 0 R /MediaBox [0 0 {width} {height}] >> endobj\n'.encode('ascii'),
    ]
    header = b'%PDF-1.4\n'
    offsets = []
    pos = len(header)
    for obj in objs:
        offsets.append(pos)
        pos += len(obj)
    xref = [f'xref\n0 {len(objs) + 1}\n0000000000 65535 f \n'.encode('ascii')]
    for off in offsets:
        xref.append(f'{off:010d} 00000 n \n'.encode('ascii'))
    trailer = f'trailer << /Size {len(objs) + 1} /Root 1 0 R >>\nstartxref\n{pos}\n%%EOF\n'.encode('ascii')
    return header + b''.join(objs) + b''.join(xref) + trailer


class CountingTests(unittest.TestCase):
    def test_matrix_is_not_an_equation_break(self):
        self.assertEqual(counter.math_rows(r'A=\begin{pmatrix}a&b\\c&d\end{pmatrix}'), (1, 1))
        self.assertEqual(counter.math_rows(r'\begin{aligned}a&=b\\c&=d\end{aligned}'), (2, 0))

    def test_exclusions_preserve_caption_and_code(self):
        source = r'''\documentclass[prl]{revtex4-2}
\begin{document}\begin{abstract}ABSTRACT\end{abstract}\maketitle
BODY \begin{equation}DISPLAY\end{equation}
\begin{table}\caption{CAPTION}\begin{tabular}{cc}CELLS\end{tabular}\end{table}
\runinsection{Acknowledgments}THANKS
\runinsection{Code availability}CODE
\bibliography{references}\input{SM.tex}\end{document}'''
        clean = counter.text_copy(source)
        for word in ('BODY', 'CAPTION', 'CODE'):
            self.assertIn(word, clean)
        for word in ('ABSTRACT', 'DISPLAY', 'CELLS', 'THANKS', 'SM.tex'):
            self.assertNotIn(word, clean)

    def test_changed_table_invalidates_review_but_caption_does_not(self):
        table = r'\caption{Old}\begin{tikzpicture}\node{A};\end{tikzpicture}'
        self.assertEqual(counter.table_fingerprint(table), counter.table_fingerprint(table.replace('Old', 'New')))
        self.assertNotEqual(counter.table_fingerprint(table), counter.table_fingerprint(table.replace('{A}', '{B}')))

    def test_unbalanced_environment_is_rejected(self):
        with self.assertRaises(ValueError):
            list(counter.environments(r'\begin{equation}x\end{align}', counter.MATH))

    def test_pdfinfo_fallback_when_fitz_missing(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            fig_dir = root / 'figures'
            fig_dir.mkdir()
            pdf_path = fig_dir / 'sample.pdf'
            pdf_path.write_bytes(b'%PDF-1.4\n')

            fake_proc = subprocess.CompletedProcess(
                args=['pdfinfo', str(pdf_path)],
                returncode=0,
                stdout='Pages:           1\nPage size:       300 x 150 pts\nPage rot:        0\n',
                stderr='',
            )
            with mock.patch.dict(sys.modules, {'fitz': None}), \
                 mock.patch.object(counter, 'ROOT', root), \
                 mock.patch.object(counter.shutil, 'which', return_value='/usr/bin/pdfinfo'), \
                 mock.patch.object(counter.subprocess, 'run', return_value=fake_proc):
                words, ratio = counter.graphics(r'\includegraphics[width=\linewidth]{figures/sample.pdf}', double=False)
                self.assertAlmostEqual(ratio, 2.0)
                self.assertAlmostEqual(words, 95.0)
                words_dbl, ratio_dbl = counter.graphics(r'\includegraphics[width=\textwidth]{figures/sample.pdf}', double=True)
                self.assertAlmostEqual(ratio_dbl, 2.0)
                self.assertAlmostEqual(words_dbl, 340.0)

    def test_pdfinfo_fallback_respects_rotation(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            pdf_path = Path(tmpdir) / 'rot.pdf'
            pdf_path.write_bytes(b'%PDF-1.4\n')
            fake_proc = subprocess.CompletedProcess(
                args=['pdfinfo', str(pdf_path)],
                returncode=0,
                stdout='Pages:           1\nPage size:       300 x 150 pts\nPage rot:        90\n',
                stderr='',
            )
            with mock.patch.dict(sys.modules, {'fitz': None}), \
                 mock.patch.object(counter.shutil, 'which', return_value='/usr/bin/pdfinfo'), \
                 mock.patch.object(counter.subprocess, 'run', return_value=fake_proc):
                ratio = counter.pdf_aspect_ratio(pdf_path, 'rot.pdf')
                self.assertAlmostEqual(ratio, 0.5)

    def test_pdfinfo_fallback_rejects_multipage_and_missing_tool(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            pdf_path = Path(tmpdir) / 'multi.pdf'
            pdf_path.write_bytes(b'%PDF-1.4\n')
            fake_proc = subprocess.CompletedProcess(
                args=['pdfinfo', str(pdf_path)],
                returncode=0,
                stdout='Pages:           2\nPage size:       300 x 150 pts\n',
                stderr='',
            )
            with mock.patch.dict(sys.modules, {'fitz': None}), \
                 mock.patch.object(counter.shutil, 'which', return_value='/usr/bin/pdfinfo'), \
                 mock.patch.object(counter.subprocess, 'run', return_value=fake_proc):
                with self.assertRaises(ValueError):
                    counter.pdf_aspect_ratio(pdf_path, 'multi.pdf')

            with mock.patch.dict(sys.modules, {'fitz': None}), \
                 mock.patch.object(counter.shutil, 'which', return_value=None):
                with self.assertRaises(ValueError):
                    counter.pdf_aspect_ratio(pdf_path, 'multi.pdf')

    @unittest.skipUnless(shutil.which('pdfinfo'), 'pdfinfo not installed')
    def test_pdfinfo_fallback_live_execution(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            pdf_path = Path(tmpdir) / 'live.pdf'
            pdf_path.write_bytes(_make_minimal_pdf(240, 120))
            with mock.patch.dict(sys.modules, {'fitz': None}):
                ratio = counter.pdf_aspect_ratio(pdf_path, 'live.pdf')
                self.assertAlmostEqual(ratio, 2.0)


if __name__ == '__main__':
    unittest.main()
