"""Pinned, read-only core imports; archived mains are never invoked."""
from pathlib import Path
import sys
_prior_path=sys.path[:]
PREVIOUS=Path(__file__).resolve().parent.parent/'normalized-norm-relation-acquisition'
OLD=PREVIOUS.parent/'dual-gram-relation-acquisition'
sys.path.insert(0,str(OLD))
import arithmetic as ar
import solver as absolute
import family_selector
sys.path.insert(0,str(PREVIOUS))
import gaussian as ga
import relative_bank as relative
import normalized_solver as normalized
sys.path[:]=_prior_path
