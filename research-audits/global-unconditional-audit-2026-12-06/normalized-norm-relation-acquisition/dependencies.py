"""Read-only reuse of pinned core functions; no archived main is invoked."""
from pathlib import Path
import sys

OLD=Path(__file__).resolve().parent.parent/'dual-gram-relation-acquisition'
sys.path.insert(0,str(OLD))
import arithmetic as ar
import solver as absolute
import family_selector
