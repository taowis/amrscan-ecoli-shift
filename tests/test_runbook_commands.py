import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


class RunbookCommandsTest(unittest.TestCase):
    def test_all_commands_is_current(self):
        result = subprocess.run(
            [sys.executable, str(ROOT / "scripts" / "runbook" / "extract_commands.py"), "--check"],
            capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)


if __name__ == "__main__":
    unittest.main()
