import argparse
from Bio.PDB import PDBParser, Selection, NeighborSearch

def analyze_contacts(pdb_file, target_chain, target_res_id, distance_cutoff=4.0):
    """
    Analyzes and prints all atomic contacts for a specific residue in a PDB file.
    """
    print(f"Loading structure from {pdb_file}...")
    
    # Initialize the parser
    parser = PDBParser(QUIET=True)
    try:
        structure = parser.get_structure("protein", pdb_file)
    except Exception as e:
        print(f"Error loading PDB file: {e}")
        return

    # Extract the target residue
    model = structure[0] # Assume the first model
    try:
        chain = model[target_chain]
        target_residue = chain[target_res_id]
        res_name = target_residue.resname
    except KeyError:
        print(f"Error: Could not find Chain {target_chain} or Residue {target_res_id} in the structure.")
        return

    print(f"Analyzing contacts for {res_name} {target_res_id} on Chain {target_chain} (Cutoff: {distance_cutoff} Å)...\n")

    # Get all atoms in the structure
    all_atoms = Selection.unfold_entities(structure, 'A')
    
    # Set up a NeighborSearch object for fast distance calculation
    ns = NeighborSearch(all_atoms)

    contact_summary = {}

    # Iterate through every atom in our target residue
    for target_atom in target_residue:
        # Find all atoms within the cutoff distance of this specific target atom
        close_atoms = ns.search(target_atom.coord, distance_cutoff)
        
        for close_atom in close_atoms:
            # Get the residue that this close atom belongs to
            close_residue = close_atom.get_parent()
            close_chain = close_residue.get_parent().id
            
            # Skip if the close atom is part of our target residue itself
            if close_residue == target_residue:
                continue
                
            # Create a unique key for the interacting residue
            res_key = f"{close_residue.resname} {close_residue.id[1]} (Chain {close_chain})"
            
            # Calculate exact distance
            distance = target_atom - close_atom
            
            interaction_detail = f"{target_atom.name} <--> {close_atom.name} ({distance:.2f} Å)"
            
            if res_key not in contact_summary:
                contact_summary[res_key] = []
            contact_summary[res_key].append(interaction_detail)

    # Print the summary
    if not contact_summary:
        print("No contacts found within the specified cutoff.")
    else:
        print("--- Contact Summary ---")
        for res, interactions in contact_summary.items():
            print(f"\nContacts with {res}:")
            for interaction in interactions:
                print(f"  - {interaction}")

if __name__ == "__main__":
    # Set up command line arguments
    parser = argparse.ArgumentParser(description="Analyze atomic contacts for a specific residue in a PDB file.")
    parser.add_argument("pdb_file", help="Path to the .pdb file")
    parser.add_argument("chain", help="The chain ID (e.g., 'A')")
    parser.add_argument("residue_id", type=int, help="The residue sequence number (e.g., 80)")
    parser.add_argument("--cutoff", type=float, default=4.0, help="Distance cutoff in Ångströms (default: 4.0)")
    
    args = parser.parse_args()
    
    analyze_contacts(args.pdb_file, args.chain, args.residue_id, args.cutoff)