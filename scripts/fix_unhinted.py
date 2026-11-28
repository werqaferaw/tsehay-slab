"""fix_unhinted.py — unhinted TrueType fonts get a 'prep' program with smart
dropout control and a 'gasp' table (smoothing at all sizes), as recommended for
open-source fonts. Usage: python3 fix_unhinted.py font.ttf [...]"""
import sys
from fontTools.ttLib import TTFont, newTable
from fontTools.ttLib.tables import ttProgram


def fix_unhinted(path):
    f = TTFont(path)
    if 'glyf' not in f:
        return
    prep = newTable('prep'); prep.program = ttProgram.Program()
    prep.program.fromAssembly(['PUSHW[]', '511', 'SCANCTRL[]', 'PUSHB[]', '4', 'SCANTYPE[]'])
    f['prep'] = prep
    gasp = newTable('gasp'); gasp.version = 1; gasp.gaspRange = {0xFFFF: 15}
    f['gasp'] = gasp
    f.save(path)


if __name__ == '__main__':
    for p in sys.argv[1:]:
        fix_unhinted(p); print("fixed", p)
