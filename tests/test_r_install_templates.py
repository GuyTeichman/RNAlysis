import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

TEMPLATE_DIR = Path(__file__).parents[1] / 'rnalysis' / 'data_files' / 'r_templates'
R_INSTALL_TEMPLATES = [
    ('limma_install.R', 'limma'),
    ('deseq2_install.R', 'DESeq2'),
    ('rsubread_install.R', 'Rsubread'),
]
RSCRIPT = shutil.which('Rscript')
SETUP_BEGIN = '# --- BEGIN RNAlysis R library setup'
SETUP_END = '# --- END RNAlysis R library setup'


def _setup_block(script: str) -> str:
    start = script.index(SETUP_BEGIN)
    end = script.index(SETUP_END, start)
    return script[start : script.index('\n', end) + 1]


class RInstallTemplateTests(unittest.TestCase):
    def test_install_templates_fail_if_package_is_still_unavailable(self):
        for script_name, package_name in R_INSTALL_TEMPLATES:
            with self.subTest(script_name=script_name):
                script = TEMPLATE_DIR.joinpath(script_name).read_text(encoding='utf-8')
                install_call = f'BiocManager::install("{package_name}"'
                load_check = f'if (!requireNamespace("{package_name}", quietly = TRUE))'

                self.assertIn(install_call, script)
                self.assertIn(load_check, script)
                self.assertLess(script.index(install_call), script.index(load_check))
                self.assertIn(f'stop("Failed to install {package_name}. The package is still unavailable.")', script)

    def test_install_templates_raise_download_timeout_and_remain_balanced(self):
        for script_name, _ in R_INSTALL_TEMPLATES:
            with self.subTest(script_name=script_name):
                script = TEMPLATE_DIR.joinpath(script_name).read_text(encoding='utf-8')

                self.assertIn('options(timeout = max(300, getOption("timeout")))', script)
                self.assertEqual(script.count('{'), script.count('}'))
                self.assertEqual(script.count('('), script.count(')'))

    @unittest.skipUnless(RSCRIPT, 'Rscript is required to parse R install templates')
    def test_install_templates_parse_as_r(self):
        for script_name, _ in R_INSTALL_TEMPLATES:
            with self.subTest(script_name=script_name):
                subprocess.run(
                    [
                        RSCRIPT,
                        '-e',
                        'parse(file=commandArgs(trailingOnly = TRUE)[1])',
                        TEMPLATE_DIR / script_name,
                    ],
                    check=True,
                    capture_output=True,
                    text=True,
                )

    def test_install_templates_share_one_library_setup_block_before_any_install(self):
        blocks = set()
        for script_name, _ in R_INSTALL_TEMPLATES:
            with self.subTest(script_name=script_name):
                script = TEMPLATE_DIR.joinpath(script_name).read_text(encoding='utf-8')
                self.assertIn(SETUP_BEGIN, script)
                block_end = script.index(SETUP_END)
                for install_call in ('install.packages(', 'BiocManager::install('):
                    self.assertLess(block_end, script.index(install_call))
                blocks.add(_setup_block(script))
        self.assertEqual(len(blocks), 1, 'the library setup block must be identical in every install template')


@unittest.skipUnless(RSCRIPT, 'Rscript is required to run the R library setup block')
class RLibrarySetupBehaviourTests(unittest.TestCase):
    """Run the shared setup block under Rscript, with OS/filesystem probes mocked from the global env."""

    def _run(self, mocks: str, user_lib: Path) -> dict:
        block = _setup_block(TEMPLATE_DIR.joinpath('deseq2_install.R').read_text(encoding='utf-8'))
        report = (
            'cat("lib1=", normalizePath(.libPaths()[1], winslash = "/", mustWork = FALSE), "\\n", sep = "")\n'
            'cat("user_lib_exists=", dir.exists(Sys.getenv("R_LIBS_USER")), "\\n", sep = "")\n'
            'cat("compile=", format(getOption("install.packages.compile.from.source")), "\\n", sep = "")\n'
        )
        with tempfile.TemporaryDirectory() as tmp:
            script = Path(tmp, 'run.R')
            script.write_text(mocks + '\n' + block + report, encoding='utf-8')
            env = dict(os.environ, R_LIBS_USER=str(user_lib))
            env.pop('R_LIBS', None)
            out = subprocess.run([RSCRIPT, script], check=True, capture_output=True, text=True, env=env).stdout
        return dict(line.split('=', 1) for line in out.splitlines() if '=' in line)

    def test_missing_user_library_is_created_and_used_when_default_library_is_not_writable(self):
        with tempfile.TemporaryDirectory() as tmp:
            user_lib = Path(tmp, 'R', 'win-library', '4.6')
            res = self._run('file.access <- function(names, mode = 0) rep(-1L, length(names))', user_lib)
            self.assertEqual(res['user_lib_exists'], 'TRUE')
            self.assertEqual(Path(res['lib1']), user_lib.resolve())

    def test_user_library_is_left_alone_when_default_library_is_writable(self):
        with tempfile.TemporaryDirectory() as tmp:
            user_lib = Path(tmp, 'R', 'win-library', '4.6')
            res = self._run('file.access <- function(names, mode = 0) rep(0L, length(names))', user_lib)
            self.assertEqual(res['user_lib_exists'], 'FALSE')
            self.assertNotEqual(Path(res['lib1']), user_lib.resolve())

    def test_binaries_only_on_windows_and_macos_without_a_toolchain(self):
        for sysname in ('Windows', 'Darwin'):
            with self.subTest(sysname=sysname), tempfile.TemporaryDirectory() as tmp:
                mocks = (
                    f'Sys.info <- function() c(sysname = "{sysname}")\n'
                    'Sys.which <- function(names) setNames(rep("", length(names)), names)'
                )
                res = self._run(mocks, Path(tmp, 'lib'))
                self.assertEqual(res['compile'], 'never')

    def test_source_builds_still_allowed_with_a_toolchain_or_on_linux(self):
        cases = {
            'Windows with toolchain': (
                'Sys.info <- function() c(sysname = "Windows")\n'
                'Sys.which <- function(names) setNames(rep("/bin/tool", length(names)), names)'
            ),
            'Linux without toolchain': (
                'Sys.info <- function() c(sysname = "Linux")\n'
                'Sys.which <- function(names) setNames(rep("", length(names)), names)'
            ),
        }
        for case, mocks in cases.items():
            with self.subTest(case=case), tempfile.TemporaryDirectory() as tmp:
                res = self._run(mocks, Path(tmp, 'lib'))
                self.assertNotEqual(res['compile'], 'never')


if __name__ == '__main__':
    unittest.main()
