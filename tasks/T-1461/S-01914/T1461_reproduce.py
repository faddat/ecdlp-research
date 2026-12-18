"""Run only the fresh, bundled T-1461 verification programs."""
import json
from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parent
    outputs = {}
    for name in ('verify', 'walk', 'symbolic'):
        process = subprocess.run(
            [sys.executable, str(root / ('T1461_' + name + '.py'))],
            cwd=root, check=True, capture_output=True, text=True, timeout=100)
        result = json.loads(process.stdout.strip().splitlines()[-1])
        assert result['ok'] is True
        outputs[name] = result
    assert outputs['verify']['curves'] == outputs['walk']['curves'] == 6
    print(json.dumps({'ok': True, 'curves': 6, 'verified_programs': 3,
                      'original_rate_refuted': True, 'details': outputs},
                     separators=(',', ':')))


if __name__ == '__main__':
    main()
