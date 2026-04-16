"""
cleanup_alts.py
---------------
PyMOL script to remove alternate conformations, keeping the highest-occupancy
conformation for each residue. Handles cases where the dominant conformation
is not always 'A'.

Usage (from PyMOL console):
    run cleanup_alts.py

Then save your cleaned structure:
    save my_protein_clean.pdb
"""

from pymol import cmd


def cleanup_alts(selection="all", output="my_protein_clean.pdb"):
    """
    Remove alternate conformations, keeping the highest-occupancy one per residue.

    Parameters
    ----------
    selection : str
        PyMOL selection to operate on (default: "all")
    output : str
        Output PDB filename (default: "my_protein_clean.pdb")
    """

    # Step 1: collect all atoms with alternate conformations
    alts = {}
    cmd.iterate(
        f"({selection}) and not alt ''",
        "alts.setdefault((chain, resi, resn), []).append((alt, q))",
        space={"alts": alts}
    )

    if not alts:
        print("No alternate conformations found.")
        return

    print(f"Found {len(alts)} residue(s) with alternate conformations:\n")
    for (chain, resi, resn), conformations in sorted(alts.items(), key=lambda x: int(x[0][1])):
        for alt, q in sorted(conformations, key=lambda x: -x[1]):
            marker = " <-- kept" if q == max(conformations, key=lambda x: x[1])[1] else ""
            print(f"  Chain {chain} | {resn} {resi} | alt {alt} | occupancy {q:.2f}{marker}")
    print()

    # Step 2: for each residue, remove all conformations except the best one
    to_remove = []
    for (chain, resi, resn), conformations in alts.items():
        best_alt = max(conformations, key=lambda x: x[1])[0]
        for alt, q in conformations:
            if alt != best_alt:
                to_remove.append(f"(chain {chain} and resi {resi} and alt {alt})")

    if to_remove:
        removal_selection = " or ".join(to_remove)
        cmd.remove(removal_selection)
        print(f"Removed {len(to_remove)} lower-occupancy conformation(s).")
    else:
        print("All residues already have a single conformation.")

    # Step 3: clean up altloc labels and reset occupancy to 1.0
    cmd.alter(selection, "alt=''")
    cmd.alter(selection, "q=1.0")
    print("Reset altloc labels and occupancy values.")

    # Step 4: save
    cmd.save(output)
    print(f"\nSaved cleaned structure to: {output}")


# Run automatically when the script is executed via `run cleanup_alts.py`
cleanup_alts()
