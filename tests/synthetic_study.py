"""Loaders for the synthetic studies the later stage tests build on.

The benchmark tests build a 150-isolate study and run every command of the
generalisation benchmark on it; the error decomposition tests add calls, a small
database and AST provenance and run every command of the decomposition on top.
The stages added for the revision all start from those two outputs, so rather
than invent a third study they reuse these, which keeps the frozen hashes, the
task list and the feature matrix consistent with what the later stages expect.

A study is built with its own copies of the study code registered under the
plain module names, because its worker processes pickle functions by module
name and the copy that is registered has to be the one the functions come from.
The caller's registrations are put back once the study is built, so the stage
under test keeps using its own copies; a stage test that runs workers of its
own therefore uses one worker, or substitutes the runner.

Not named test_*.py, so unittest discovery does not collect it.
"""

import importlib.util
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
STUDY_MODULES = ("generalisation_benchmark", "error_decomposition", "representation_sensitivity")
_loaded = {}


def _load_module(name, filename):
    if name in _loaded:
        return _loaded[name]
    spec = importlib.util.spec_from_file_location(name, ROOT / "tests" / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    _loaded[name] = module
    return module


def _registered():
    return {k: sys.modules.get(k) for k in STUDY_MODULES}


def _restore(saved):
    for key, value in saved.items():
        if value is not None:
            sys.modules[key] = value


def _build(name, filename, expected_codes):
    saved = _registered()
    module = _load_module(name, filename)
    for key in STUDY_MODULES:
        own = getattr(module, {"generalisation_benchmark": "gb", "error_decomposition": "ed",
                               "representation_sensitivity": "rs"}[key], None)
        if own is not None:
            sys.modules[key] = own

    class Study(module.EndToEndTests):
        pass

    try:
        Study.setUpClass()
    finally:
        _restore(saved)
    assert Study.codes == [0] * expected_codes, Study.codes
    return Study


def load_benchmark_study():
    """The 150-isolate study with every generalisation benchmark command run. Caller calls tearDownClass."""
    return _build("_gb_study", "test_generalisation_benchmark.py", 6)


def load_decomposition_study():
    """The same study with every error decomposition command run on top. Caller calls tearDownClass."""
    return _build("_ed_study", "test_error_decomposition.py", 9)
