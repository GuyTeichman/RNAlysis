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

    # The default library's writability is probed with file.access() (Unix) and, like install.packages() does on
    # Windows, by trying to create a '_test_dir_<pid>' folder in it. These mocks drive both probes.
    UNWRITABLE = (
        'file.access <- function(names, mode = 0) rep(-1L, length(names))\n'
        'dir.create <- function(path, ...) if (grepl("_test_dir_", path)) FALSE else base::dir.create(path, ...)\n'
    )
    WRITABLE = (
        'file.access <- function(names, mode = 0) rep(0L, length(names))\n'
        'dir.create <- function(path, ...) if (grepl("_test_dir_", path)) TRUE else base::dir.create(path, ...)\n'
    )

    def _run(self, mocks: str, user_lib: str, cwd: str) -> dict:
        block = _setup_block(TEMPLATE_DIR.joinpath('deseq2_install.R').read_text(encoding='utf-8'))
        report = (
            'cat("lib1=", normalizePath(.libPaths()[1], winslash = "/", mustWork = FALSE), "\n", sep = "")\n'
            'cat("compile=", format(getOption("install.packages.compile.from.source")), "\n", sep = "")\n'
        )
        script = Path(cwd, 'run.R')
        script.write_text(mocks + '\n' + block + report, encoding='utf-8')
        env = dict(os.environ, R_LIBS_USER=user_lib)
        env.pop('R_LIBS', None)
        out = subprocess.run([RSCRIPT, script], check=True, capture_output=True, text=True, env=env, cwd=cwd).stdout
        return dict(line.split('=', 1) for line in out.splitlines() if '=' in line)

    def test_missing_user_library_is_created_and_used_when_default_library_is_not_writable(self):
        with tempfile.TemporaryDirectory() as tmp:
            user_lib = Path(tmp, 'R', 'win-library', '4.6')
            res = self._run(self.UNWRITABLE, str(user_lib), tmp)
            self.assertTrue(user_lib.is_dir())
            self.assertEqual(Path(res['lib1']), user_lib.resolve())

    def test_user_library_is_left_alone_when_default_library_is_writable(self):
        with tempfile.TemporaryDirectory() as tmp:
            user_lib = Path(tmp, 'R', 'win-library', '4.6')
            res = self._run(self.WRITABLE, str(user_lib), tmp)
            self.assertFalse(user_lib.exists())
            self.assertNotEqual(Path(res['lib1']), user_lib.resolve())

    @unittest.skipUnless(os.name == 'nt', 'the folder-creation writability probe is only used on Windows')
    def test_windows_trusts_the_folder_creation_probe_over_file_access(self):
        # install.packages() itself ignores file.access() on Windows ("unreliable on Windows, especially >= Vista").
        mocks = (
            'file.access <- function(names, mode = 0) rep(0L, length(names))\n'
            'dir.create <- function(path, ...) if (grepl("_test_dir_", path)) FALSE else base::dir.create(path, ...)\n'
        )
        with tempfile.TemporaryDirectory() as tmp:
            user_lib = Path(tmp, 'R', 'win-library', '4.6')
            res = self._run(mocks, str(user_lib), tmp)
            self.assertEqual(Path(res['lib1']), user_lib.resolve())

    def test_disabled_or_relative_user_library_is_never_created(self):
        # R_LIBS_USER=NULL deliberately disables the user library; a relative path would land in the working dir.
        for user_lib in ('NULL', 'relative/lib', ''):
            with self.subTest(user_lib=user_lib), tempfile.TemporaryDirectory() as tmp:
                res = self._run(self.UNWRITABLE, user_lib, tmp)
                self.assertEqual(sorted(p.name for p in Path(tmp).iterdir()), ['run.R'])
                self.assertFalse(Path(res['lib1']).resolve().is_relative_to(Path(tmp).resolve()))

    def test_binaries_preferred_on_windows_only(self):
        for sysname in ('Windows', 'Darwin', 'Linux'):
            with self.subTest(sysname=sysname), tempfile.TemporaryDirectory() as tmp:
                res = self._run(f'Sys.info <- function() c(sysname = "{sysname}")\n', str(Path(tmp, 'lib')), tmp)
                if sysname == 'Windows':
                    self.assertEqual(res['compile'], 'never')
                else:  # R's own default is left untouched
                    self.assertNotEqual(res['compile'], 'never')


if __name__ == '__main__':
    unittest.main()
