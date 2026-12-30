"""The kernels that can be compared. To add one: a module with a class (base.py says what it has to do) and a line here."""
from .ek import Ek
from .occt import Occt
from .rhino import Rhino

REGISTRY = {"ek": Ek, "rhino": Rhino, "occt": Occt}
DEFAULT = ("ek", "rhino", "occt")


def make(name):
    """`ek`, `rhino`, ...; `ek@<git ref>`: a kernel that takes a version"""
    k, _, ref = name.partition("@")
    if k not in REGISTRY: raise SystemExit("知らないカーネル: %s（ある: %s）" % (name, ", ".join(REGISTRY)))
    if ref and k != "ek": raise SystemExit("%s は版を選べない" % k)
    return REGISTRY[k](ref) if ref else REGISTRY[k]()
