import pytest

@pytest.fixture(scope="session", autouse=True)
def set_up_overall(request):
    import glob
    import os

    test_directory = os.path.dirname(os.path.realpath(__file__))
    existing = set()
    for pattern in ('*pdb', '*csv', '*.yaml'):
        existing.update(glob.glob(os.path.join(test_directory, pattern)))
    request.addfinalizer(lambda: tear_down(existing, test_directory))

def tear_down(existing=(), test_directory=None):
    import os
    import glob

    test_directory = test_directory or os.path.dirname(os.path.realpath(__file__))
    patterns = ['*pdb', '*csv', '*.yaml']
    pytest_scratches = []
    for pat in patterns:
        pytest_scratches.extend(glob.glob(os.path.join(test_directory, pat)))
    for fl in pytest_scratches:
        if fl not in existing:
            os.unlink(fl)
