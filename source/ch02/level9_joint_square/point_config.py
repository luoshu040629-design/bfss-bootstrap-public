from fractions import Fraction
import json
from pathlib import Path
ROOT=Path(__file__).resolve().parent
CONFIG=json.loads((ROOT/'point-config.json').read_text())
X2_PAIR=CONFIG['X2ExactRational']
X2=Fraction(*X2_PAIR)
X2_DECIMAL=CONFIG['X2Decimal']
CACHED_ROOT=Path(CONFIG['CachedAssemblyRoot'])
