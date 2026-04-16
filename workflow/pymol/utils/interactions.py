"""
list_contacts.py — PyMOL extension for listing inter-chain H-bonds and salt bridges
Uses pure Python distance math — no reliance on get_raw_distances.

Usage (after `run list_contacts.py`):

    list_hbonds      [sel1 [, sel2 [, cutoff]]]
    list_saltbridges [sel1 [, sel2 [, cutoff]]]
    list_contacts    [sel1 [, sel2]]

Examples:
    list_contacts chain A, chain B
    list_hbonds chain A, chain B, 3.2
    list_saltbridges chain A, chain B, 4.5
"""

from pymol import cmd
import math


# ---------------------------------------------------------------------------
# Residue definitions
# ---------------------------------------------------------------------------

POLAR_ATOMS = {
    "N", "O", "OD1", "OD2", "OE1", "OE2", "OG", "OG1", "OH",
    "ND1", "ND2", "NE",  "NE1", "NE2", "NH1", "NH2", "NZ", "SG"
}

POS_CHARGED = {
    "ARG": {"NH1", "NH2", "NE"},
    "LYS": {"NZ"},
    "HIS": {"ND1", "NE2"},
}

NEG_CHARGED = {
    "ASP": {"OD1", "OD2"},
    "GLU": {"OE1", "OE2"},
}


# ---------------------------------------------------------------------------
# Core: collect atoms with coordinates
# ---------------------------------------------------------------------------

def _collect_atoms(selection):
    """Return list of dicts with chain/resn/resi/name/coord for a selection."""
    atoms = []
    cmd.iterate_state(
        1, selection,
        "atoms.append({'chain': chain, 'resn': resn, 'resi': resi, "
        "'name': name, 'coord': (x, y, z)})",
        space={"atoms": atoms}
    )
    return atoms


def _dist(a, b):
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))


def _label(atom):
    return f"{atom['chain']}/{atom['resn']}{atom['resi']}/{atom['name']}"


# ---------------------------------------------------------------------------
# Visualization
# ---------------------------------------------------------------------------

def _visualize(results, obj_name, color, dash_width=3):
    """Draw one distance line per contact, grouped under obj_name."""
    cmd.delete(obj_name)
    if not results:
        return
    for i, (a, b, _d) in enumerate(results):
        sel_a = f"chain {a['chain']} and resi {a['resi']} and name {a['name']}"
        sel_b = f"chain {b['chain']} and resi {b['resi']} and name {b['name']}"
        dist_name = f"{obj_name}_{i+1}"
        cmd.distance(dist_name, sel_a, sel_b)
        cmd.set("dash_color",  color,      dist_name)
        cmd.set("dash_width",  dash_width, dist_name)
        cmd.set("dash_gap",    0.3,        dist_name)
        cmd.set("dash_length", 0.4,        dist_name)
        cmd.set("label_size",  12,         dist_name)
        cmd.group(obj_name, dist_name)
    print(f"  Visualization: '{obj_name}' ({len(results)} dashes, color={color})")


# ---------------------------------------------------------------------------
# Core: find contacts
# ---------------------------------------------------------------------------

def _find_hbonds(atoms_a, atoms_b, cutoff):
    """Find polar heavy-atom contacts between two atom lists."""
    results = []
    for a in atoms_a:
        if a["name"] not in POLAR_ATOMS:
            continue
        for b in atoms_b:
            if b["name"] not in POLAR_ATOMS:
                continue
            d = _dist(a["coord"], b["coord"])
            if d <= cutoff:
                results.append((a, b, d))
    return results


def _find_saltbridges(atoms_a, atoms_b, cutoff):
    """Find salt bridges: pos-charged atoms on one side, neg-charged on other."""
    results = []
    pairs_seen = set()

    for a in atoms_a:
        for b in atoms_b:
            a_pos = a["resn"] in POS_CHARGED and a["name"] in POS_CHARGED.get(a["resn"], set())
            a_neg = a["resn"] in NEG_CHARGED and a["name"] in NEG_CHARGED.get(a["resn"], set())
            b_pos = b["resn"] in POS_CHARGED and b["name"] in POS_CHARGED.get(b["resn"], set())
            b_neg = b["resn"] in NEG_CHARGED and b["name"] in NEG_CHARGED.get(b["resn"], set())

            is_sb = (a_pos and b_neg) or (a_neg and b_pos)
            if not is_sb:
                continue

            d = _dist(a["coord"], b["coord"])
            if d > cutoff:
                continue

            key = frozenset([
                (a["chain"], a["resn"], a["resi"], a["name"]),
                (b["chain"], b["resn"], b["resi"], b["name"]),
            ])
            if key in pairs_seen:
                continue
            pairs_seen.add(key)
            results.append((a, b, d))

    return results


# ---------------------------------------------------------------------------
# Printing
# ---------------------------------------------------------------------------

def _print_table(results, title):
    if not results:
        print(f"\n{'='*62}")
        print(f"  {title}")
        print(f"{'='*62}")
        print("  (none found)\n")
        return

    results = sorted(results, key=lambda x: x[2])
    col_w = max(len(_label(a)) for a, b, d in results)
    col_w = max(col_w, 18)

    print(f"\n{'='*62}")
    print(f"  {title}  ({len(results)} contacts)")
    print(f"{'='*62}")
    print(f"  {'Atom 1':<{col_w}}    {'Atom 2':<{col_w}}   Dist (A)")
    print(f"  {'-'*col_w}    {'-'*col_w}   --------")
    for a, b, d in results:
        print(f"  {_label(a):<{col_w}}  <->  {_label(b):<{col_w}}   {d:.2f}")
    print()


# ---------------------------------------------------------------------------
# Public commands
# ---------------------------------------------------------------------------

def list_hbonds(sel1="chain A", sel2="chain B", cutoff=3.5):
    """
    List H-bonds / polar contacts between sel1 and sel2.

    Arguments:
        sel1   -- first selection  (default: chain A)
        sel2   -- second selection (default: chain B)
        cutoff -- distance cutoff in Angstroms (default: 3.5)
    """
    cutoff = float(cutoff)
    atoms_a = _collect_atoms(sel1)
    atoms_b = _collect_atoms(sel2)

    if not atoms_a or not atoms_b:
        print(f"ERROR: No atoms found. Check selections: '{sel1}', '{sel2}'")
        print(f"  Objects in session: {cmd.get_names()}")
        return

    results = _find_hbonds(atoms_a, atoms_b, cutoff)
    _print_table(results, f"H-bonds / polar contacts  [{sel1}] <-> [{sel2}]  <= {cutoff} A")
    _visualize(results, "hbonds_vis", color="cyan")


def list_saltbridges(sel1="chain A", sel2="chain B", cutoff=4.0):
    """
    List salt bridges between sel1 and sel2.

    Arguments:
        sel1   -- first selection  (default: chain A)
        sel2   -- second selection (default: chain B)
        cutoff -- distance cutoff in Angstroms (default: 4.0)
    """
    cutoff = float(cutoff)
    atoms_a = _collect_atoms(sel1)
    atoms_b = _collect_atoms(sel2)

    if not atoms_a or not atoms_b:
        print(f"ERROR: No atoms found. Check selections: '{sel1}', '{sel2}'")
        print(f"  Objects in session: {cmd.get_names()}")
        return

    results = _find_saltbridges(atoms_a, atoms_b, cutoff)
    _print_table(results, f"Salt bridges  [{sel1}] <-> [{sel2}]  <= {cutoff} A")
    _visualize(results, "saltbridges_vis", color="yellow", dash_width=4)


def list_contacts(sel1="chain A", sel2="chain B"):
    """
    Run both list_saltbridges and list_hbonds between sel1 and sel2.

    Arguments:
        sel1 -- first selection  (default: chain A)
        sel2 -- second selection (default: chain B)
    """
    list_saltbridges(sel1, sel2)
    list_hbonds(sel1, sel2)


# ---------------------------------------------------------------------------
# Registration
# ---------------------------------------------------------------------------

cmd.extend("list_hbonds",      list_hbonds)
cmd.extend("list_saltbridges", list_saltbridges)
cmd.extend("list_contacts",    list_contacts)

print("list_contacts.py loaded.")
print("  Commands: list_hbonds, list_saltbridges, list_contacts")
print("  Usage:    list_contacts chain A, chain B")
