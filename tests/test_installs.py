from pathlib import Path
from unittest.mock import MagicMock

import pytest

from rnalysis.exceptions import InternalError
from rnalysis.utils import installs
from rnalysis.utils.installs import *

# Constants for mocking
MOCK_JDK_DIRS = [f'jdk-{installs.JDK_VERSION}.0.1', 'jdk-16', 'jdk-15']
MOCK_JDK_VERSION_OUTPUT = f'java version {installs.JDK_VERSION}'


@pytest.fixture
def mock_jdk_install(monkeypatch):
    monkeypatch.setattr('pathlib.Path.exists', lambda self: True)
    monkeypatch.setattr('subprocess.check_output', lambda *args, **kwargs: MOCK_JDK_VERSION_OUTPUT)
    monkeypatch.setattr(installs, 'get_jdk_path', lambda: JDK_ROOT.joinpath(f'{MOCK_JDK_DIRS[0]}/bin'))


# Test get_jdk_path
def test_get_jdk_path_success(monkeypatch):
    monkeypatch.setattr('os.listdir', lambda x: MOCK_JDK_DIRS)
    monkeypatch.setattr('os.path.isdir', lambda x: True)
    monkeypatch.setattr('pathlib.Path.rglob', lambda self, pattern: [JDK_ROOT.joinpath(f'{MOCK_JDK_DIRS[0]}/bin/java')])
    expected_path = JDK_ROOT.joinpath(f'{MOCK_JDK_DIRS[0]}/bin')
    assert get_jdk_path() == expected_path


def test_get_jdk_path_failure(monkeypatch):
    monkeypatch.setattr('os.listdir', lambda x: [])
    assert get_jdk_path() == Path()


# Test is_jdk_installed
def test_is_jdk_installed_success(monkeypatch, mock_jdk_install):
    assert is_jdk_installed()


def test_is_jdk_installed_failure_no_dir(monkeypatch):
    monkeypatch.setattr('pathlib.Path.exists', lambda self: False)
    assert not is_jdk_installed()


def test_is_jdk_installed_failure_wrong_version(monkeypatch):
    monkeypatch.setattr('pathlib.Path.exists', lambda self: True)
    monkeypatch.setattr(
        'subprocess.check_output',
        lambda *args, **kwargs: MOCK_JDK_VERSION_OUTPUT.replace(str(installs.JDK_VERSION), '15'),
    )
    assert not is_jdk_installed()


def test_is_jdk_installed_subprocess_error(monkeypatch):
    def mock_check_output(*args, **kwargs):
        raise subprocess.CalledProcessError(1, 'cmd')

    monkeypatch.setattr('pathlib.Path.exists', lambda self: True)
    monkeypatch.setattr('subprocess.check_output', mock_check_output)
    assert not is_jdk_installed()

    # Test install_jdk


def test_install_jdk_not_installed(monkeypatch):
    monkeypatch.setattr(installs, 'is_jdk_installed', lambda: False)
    monkeypatch.setattr('pathlib.Path.exists', lambda self: False)
    mock_install = MagicMock()
    monkeypatch.setattr('jdk.install', mock_install)
    install_jdk()
    mock_install.assert_called_once()


def test_install_jdk_already_installed(monkeypatch):
    monkeypatch.setattr(installs, 'is_jdk_installed', lambda: True)
    mock_install = MagicMock()
    monkeypatch.setattr('jdk.install', mock_install)
    install_jdk()
    mock_install.assert_not_called()


def test_install_jdk_retries_transient_download_error(monkeypatch):
    monkeypatch.setattr(installs, 'is_jdk_installed', lambda: False)
    monkeypatch.setattr('pathlib.Path.exists', lambda self: False)
    monkeypatch.setattr('time.sleep', lambda *args, **kwargs: None)  # don't actually wait between retries
    attempts = {'n': 0}

    def flaky_install(*args, **kwargs):
        attempts['n'] += 1
        if attempts['n'] < 3:
            raise installs.jdk.JdkError('Remote end closed connection without response')

    monkeypatch.setattr('jdk.install', flaky_install)
    install_jdk()
    assert attempts['n'] == 3  # failed twice, succeeded on the third try


def test_install_jdk_reraises_after_exhausting_retries(monkeypatch):
    monkeypatch.setattr(installs, 'is_jdk_installed', lambda: False)
    monkeypatch.setattr('pathlib.Path.exists', lambda self: False)
    monkeypatch.setattr('time.sleep', lambda *args, **kwargs: None)
    attempts = {'n': 0}

    def always_fail(*args, **kwargs):
        attempts['n'] += 1
        raise installs.jdk.JdkError('Remote end closed connection without response')

    monkeypatch.setattr('jdk.install', always_fail)
    with pytest.raises(installs.jdk.JdkError):
        install_jdk()
    assert attempts['n'] == 3  # gives up after 3 attempts


# Test is_picard_installed
def test_is_picard_installed_success(monkeypatch, mock_jdk_install):
    monkeypatch.setattr(io, 'run_subprocess', lambda *args, **kwargs: (None, ['Version']))
    assert is_picard_installed()


def test_is_picard_installed_failure(monkeypatch):
    monkeypatch.setattr(io, 'run_subprocess', lambda *args, **kwargs: (None, []))
    assert not is_picard_installed()


def test_is_picard_installed_file_not_found_error(monkeypatch):
    def mock_run_subprocess(*args, **kwargs):
        raise FileNotFoundError()

    monkeypatch.setattr(io, 'run_subprocess', mock_run_subprocess)
    assert not is_picard_installed()


# Test install_picard
def test_install_picard_not_installed(monkeypatch):
    monkeypatch.setattr(installs, 'is_picard_installed', lambda: False)
    monkeypatch.setattr(installs, 'install_jdk', MagicMock())
    monkeypatch.setattr('urllib.request.urlopen', MagicMock())
    monkeypatch.setattr('builtins.open', MagicMock())
    install_picard()


def test_install_picard_found_installation(monkeypatch, mock_jdk_install):
    monkeypatch.setattr(installs, 'is_picard_installed', lambda: True)
    mock_open = MagicMock()
    monkeypatch.setattr(installs, 'urlopen', mock_open)
    monkeypatch.setattr(installs, 'copyfileobj', mock_open)
    install_jdk()
    mock_open.assert_not_called()


def test_install_limma():
    install_limma()


def test_install_deseq2():
    install_deseq2()


def test_install_rsubread():
    install_rsubread()


# --- R install failure guidance -------------------------------------------------------------------
# A failing R package installation (most often: no write permission to R's library folder) raises
# ChildProcessError out of io.run_r_script. These pin that the write-permission guidance actually
# reaches the user, and that the underlying R error stays chained so its output is still visible.

R_INSTALLERS = [(install_limma, 'limma'), (install_deseq2, 'DESeq2'), (install_rsubread, 'RSubread')]


@pytest.mark.parametrize('installer,package_name', R_INSTALLERS)
def test_r_installer_surfaces_permission_guidance(monkeypatch, installer, package_name):
    original = ChildProcessError(
        "R script failed to execute: 'Error in install.packages: unable to create /usr/lib/R/library'."
    )

    def raise_child_process_error(*args, **kwargs):
        raise original

    monkeypatch.setattr(installs.io, 'run_r_script', raise_child_process_error)

    with pytest.raises(ChildProcessError) as err:
        installer()

    message = str(err.value)
    assert f'Failed to install {package_name}' in message
    assert "write permission to R's library folder" in message
    assert f'install {package_name} manually' in message
    # the guidance is an environment problem, not an RNAlysis bug - no report-a-bug suffix
    assert 'bug in RNAlysis' not in message
    # the original R failure stays chained so its output remains visible
    assert err.value.__cause__ is original


@pytest.mark.parametrize('installer,package_name', R_INSTALLERS)
def test_r_installer_propagates_internal_error_unchanged(monkeypatch, installer, package_name):
    """A missing bundled install script is an RNAlysis bug, not a permissions problem - it must not
    be relabelled as one."""
    original = InternalError('Could not find the requested R script: some/path.R')

    def raise_internal_error(*args, **kwargs):
        raise original

    monkeypatch.setattr(installs.io, 'run_r_script', raise_internal_error)

    with pytest.raises(InternalError) as err:
        installer()
    assert err.value is original
    assert "write permission to R's library folder" not in str(err.value)


# --- Shared R pre-install setup ---------------------------------------------------------------------
# Every bundled install script runs with install_setup.R prepended, so new tools get it automatically.

R_INSTALLER_SCRIPTS = [
    (install_limma, 'limma_install.R'),
    (install_deseq2, 'deseq2_install.R'),
    (install_rsubread, 'rsubread_install.R'),
]


@pytest.mark.parametrize('installer,script_name', R_INSTALLER_SCRIPTS)
def test_r_installer_runs_template_with_shared_setup_prepended(monkeypatch, installer, script_name):
    templates = Path(installs.__file__).parent.parent / 'data_files' / 'r_templates'
    setup = templates.joinpath('install_setup.R').read_text(encoding='utf-8')
    template = templates.joinpath(script_name).read_text(encoding='utf-8')
    calls = []

    def fake_run_r_script(script_path, r_installation_folder='auto'):
        calls.append((Path(script_path), Path(script_path).read_text(encoding='utf-8'), r_installation_folder))

    monkeypatch.setattr(installs.io, 'run_r_script', fake_run_r_script)
    installer('some/R/folder')

    assert len(calls) == 1
    script_path, content, r_folder = calls[0]
    assert content.startswith(setup)
    assert content.endswith(template)
    assert r_folder == 'some/R/folder'
    # the assembled script is a temporary file, removed once R has run
    assert not script_path.exists()


def test_build_r_install_script_missing_template_is_internal_error():
    with pytest.raises(InternalError):
        installs._build_r_install_script('no_such_tool_install.R')
