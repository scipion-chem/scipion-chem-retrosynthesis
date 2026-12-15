# -*- coding: utf-8 -*-

"""
Export AiZynthFinder retrosynthesis routes.

Outputs per route:
    RouteN.png
    RouteN.sdf
    RouteN_Reaction1.rxn
    RouteN_Reaction2.rxn
    ...
    RouteN_reactions.csv

The script must be executed in the AiZynthFinder environment.
"""

import os
import sys
import csv
import json
import argparse
import traceback

from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from aizynthfinder.reactiontree import ReactionTree


# =============================================================
# MOLECULE EXTRACTION
# =============================================================

def extract_molecules(node, output=None, depth=0, is_root=True):
    """
    Extract all molecule nodes from a retrosynthesis route.

    Each occurrence is retained, including repeated molecules
    at different positions in the route.
    """

    if output is None:
        output = []

    if node.get('type') == 'mol':

        children = node.get('children', [])

        if is_root:
            role = 'target'
        elif children:
            role = 'intermediate'
        else:
            role = 'precursor'

        output.append({
            'smiles': node.get('smiles'),
            'role': role,
            'depth': depth,
            'in_stock': node.get('in_stock', False)
        })

    for child in node.get('children', []):

        next_depth = depth

        if node.get('type') == 'reaction':
            next_depth = depth + 1

        extract_molecules(
            child,
            output=output,
            depth=next_depth,
            is_root=False
        )

    return output


# =============================================================
# SAVE ALL MOLECULES AS SDF
# =============================================================

def export_sdf(molecules, output_file, route_idx):

    writer = Chem.SDWriter(str(output_file))

    exported = 0
    failed = 0

    try:

        for idx, molecule in enumerate(molecules, start=1):

            smiles = molecule.get('smiles')

            if not smiles:
                failed += 1
                continue

            mol = Chem.MolFromSmiles(smiles)

            if mol is None:
                print(
                    "WARNING: Could not parse molecule SMILES: {}".format(
                        smiles
                    )
                )
                failed += 1
                continue

            # Molecule identification.
            mol.SetProp(
                '_Name',
                'Route{}_{}_{}'.format(
                    route_idx,
                    molecule['role'],
                    idx
                )
            )

            # Route information.
            mol.SetProp('Route', str(route_idx))
            mol.SetProp('Role', molecule['role'])
            mol.SetProp('Depth', str(molecule['depth']))
            mol.SetProp('InStock', str(molecule['in_stock']))
            mol.SetProp('SMILES', smiles)

            writer.write(mol)

            exported += 1

    finally:
        writer.close()

    print(
        "SDF exported: {} molecules ({} failed) -> {}".format(
            exported,
            failed,
            output_file
        )
    )

    return exported


# =============================================================
# EXTRACT INDIVIDUAL REACTIONS
# =============================================================

def extract_reactions(node, reactions=None, depth=1):

    """
    Extract reactions from the retrosynthesis tree.

    AiZynthFinder stores reaction nodes between molecule nodes.

    The mapped reaction SMILES are normally stored in:

        metadata.mapped_reaction_smiles

    AiZynthFinder stores these in retrosynthetic direction:

        product >> reactants

    They are reversed here to obtain:

        reactants >> product
    """

    if reactions is None:
        reactions = []

    if node.get('type') == 'mol':

        for child in node.get('children', []):

            extract_reactions(
                child,
                reactions=reactions,
                depth=depth
            )

    elif node.get('type') == 'reaction':

        metadata = node.get('metadata', {})

        mapped_smiles = metadata.get(
            'mapped_reaction_smiles'
        )

        reaction_info = {
            'depth': depth,
            'mapped_reaction_smiles': mapped_smiles,
            'retro_smiles': node.get('smiles'),
            'reactants': [],
            'products': [],
            'forward_smiles': None
        }

        # Obtain reactants from child molecule nodes.
        for child in node.get('children', []):

            if child.get('type') == 'mol':

                smiles = child.get('smiles')

                if smiles:
                    reaction_info['reactants'].append(smiles)

        # The parent molecule is the reaction product.
        # It is obtained from the reaction's parent in the tree.
        # This is filled in by the recursive traversal below.

        reactions.append(reaction_info)

        for child in node.get('children', []):

            extract_reactions(
                child,
                reactions=reactions,
                depth=depth + 1
            )

    return reactions


def collect_reactions(node, reactions=None, depth=1):

    """
    Traverse molecule -> reaction -> molecule nodes while
    preserving the product associated with each reaction.
    """

    if reactions is None:
        reactions = []

    if node.get('type') != 'mol':
        return reactions

    product_smiles = node.get('smiles')

    for reaction_node in node.get('children', []):

        if reaction_node.get('type') != 'reaction':
            continue

        metadata = reaction_node.get('metadata', {})

        mapped_smiles = metadata.get(
            'mapped_reaction_smiles'
        )

        reactants = [
            child.get('smiles')
            for child in reaction_node.get('children', [])
            if child.get('type') == 'mol'
            and child.get('smiles')
        ]

        reactions.append({
            'step': len(reactions) + 1,
            'depth': depth,
            'product': product_smiles,
            'reactants': reactants,
            'mapped_reaction_smiles': mapped_smiles,
            'retro_smiles': reaction_node.get('smiles'),
            'forward_smiles': None
        })

        # Continue into the reactant molecules.
        for child in reaction_node.get('children', []):

            if child.get('type') == 'mol':

                collect_reactions(
                    child,
                    reactions=reactions,
                    depth=depth + 1
                )

    return reactions


# =============================================================
# CONVERT RETROSYNTHETIC REACTION TO FORWARD REACTION
# =============================================================

def get_forward_reaction(reaction_info):

    """
    Return a forward reaction SMILES.

    Priority:
        1. AiZynthFinder mapped reaction SMILES.
        2. Reconstructed reaction from tree molecule nodes.
    """

    mapped_smiles = reaction_info.get(
        'mapped_reaction_smiles'
    )

    if mapped_smiles:

        product, separator, reactants = mapped_smiles.partition('>>')

        if separator and product and reactants:

            # Reverse retrosynthetic direction.
            forward_smiles = '{}>>{}'.format(
                reactants,
                product
            )

            reaction_info['forward_smiles'] = forward_smiles

            reaction_info['mapping_available'] = True

            return forward_smiles

    # Fallback: reconstruct from the route tree.
    reactants = reaction_info.get('reactants', [])
    product = reaction_info.get('product')

    if reactants and product:

        forward_smiles = '{}>>{}'.format(
            '.'.join(reactants),
            product
        )

        reaction_info['forward_smiles'] = forward_smiles

        reaction_info['mapping_available'] = False

        return forward_smiles

    raise ValueError(
        "Could not reconstruct reaction SMILES for step {}".format(
            reaction_info.get('step')
        )
    )


# =============================================================
# EXPORT RXN FILE
# =============================================================

def export_rxn(reaction_smiles, output_file):

    """
    Convert reaction SMILES into an MDL RXN file.

    RDKit interprets the reaction SMILES as a chemical reaction
    and writes an RXN file that can be imported into ChemDraw.
    """

    reaction = rdChemReactions.ReactionFromSmarts(
        reaction_smiles,
        useSmiles=True
    )

    if reaction is None:

        raise ValueError(
            "RDKit could not parse reaction SMILES: {}".format(
                reaction_smiles
            )
        )

    reaction.Initialize()

    rxn_block = rdChemReactions.ReactionToRxnBlock(
        reaction
    )

    with open(output_file, 'w') as f:
        f.write(rxn_block)

    return reaction


# =============================================================
# EXPORT REACTION SUMMARY
# =============================================================

def export_reaction_summary(reactions, output_file, route_idx):

    fields = [
        'route',
        'step',
        'depth',
        'reactants',
        'product',
        'forward_reaction_smiles',
        'mapping_available',
        'rxn_file',
        'export_status'
    ]

    with open(output_file, 'w', newline='') as f:

        writer = csv.DictWriter(
            f,
            fieldnames=fields
        )

        writer.writeheader()

        for reaction in reactions:

            writer.writerow({

                'route': route_idx,

                'step': reaction.get('step'),

                'depth': reaction.get('depth'),

                'reactants': '.'.join(
                    reaction.get('reactants', [])
                ),

                'product': reaction.get('product'),

                'forward_reaction_smiles': reaction.get(
                    'forward_smiles'
                ),

                'mapping_available': reaction.get(
                    'mapping_available', False
                ),

                'rxn_file': reaction.get('rxn_file'),

                'export_status': reaction.get(
                    'export_status'
                )
            })


# =============================================================
# EXPORT ONE COMPLETE ROUTE
# =============================================================

def export_route(route, route_idx, output_dir):

    print("\n============================================")
    print("EXPORTING ROUTE {}".format(route_idx))
    print("============================================")

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # ---------------------------------------------------------
    # 1. Generate route image.
    # ---------------------------------------------------------

    png_file = output_dir / 'Route{}.png'.format(route_idx)

    try:

        tree = ReactionTree.from_dict(route)

        image = tree.to_image(show_all=True)

        image.save(str(png_file))

        print("Route image saved: {}".format(png_file))

    except Exception as e:

        print(
            "WARNING: Could not generate route image: {}".format(e)
        )

        traceback.print_exc()

    # ---------------------------------------------------------
    # 2. Extract all molecule nodes.
    # ---------------------------------------------------------

    molecules = extract_molecules(route)

    target_count = sum(
        1 for mol in molecules if mol['role'] == 'target'
    )

    intermediate_count = sum(
        1 for mol in molecules if mol['role'] == 'intermediate'
    )

    precursor_count = sum(
        1 for mol in molecules if mol['role'] == 'precursor'
    )

    print("Target molecules: {}".format(target_count))
    print("Intermediate molecules: {}".format(intermediate_count))
    print("Terminal precursors: {}".format(precursor_count))

    # ---------------------------------------------------------
    # 3. Export all molecules into one SDF.
    # ---------------------------------------------------------

    sdf_file = output_dir / 'Route{}.sdf'.format(route_idx)

    export_sdf(
        molecules,
        sdf_file,
        route_idx
    )

    # ---------------------------------------------------------
    # 4. Extract reactions.
    # ---------------------------------------------------------

    reactions = collect_reactions(route)

    print("Total reactions: {}".format(len(reactions)))

    # ---------------------------------------------------------
    # 5. Export individual RXN files.
    # ---------------------------------------------------------

    for reaction in reactions:

        step = reaction['step']

        rxn_file = output_dir / 'Route{}_Reaction{}.rxn'.format(
            route_idx,
            step
        )

        try:

            reaction_smiles = get_forward_reaction(reaction)

            export_rxn(
                reaction_smiles,
                rxn_file
            )

            reaction['rxn_file'] = rxn_file.name
            reaction['export_status'] = 'success'

            print(
                "Reaction {} exported: {}".format(
                    step,
                    rxn_file
                )
            )

        except Exception as e:

            reaction['rxn_file'] = None
            reaction['export_status'] = 'failed'

            print(
                "WARNING: Reaction {} could not be exported: {}".format(
                    step,
                    e
                )
            )

            traceback.print_exc()

    # ---------------------------------------------------------
    # 6. Export reaction summary.
    # ---------------------------------------------------------

    csv_file = output_dir / 'Route{}_reactions.csv'.format(
        route_idx
    )

    export_reaction_summary(
        reactions,
        csv_file,
        route_idx
    )

    print("\nRoute {} export completed.".format(route_idx))


# =============================================================
# MAIN
# =============================================================

def main():

    parser = argparse.ArgumentParser(
        description="Export AiZynthFinder retrosynthesis routes."
    )

    parser.add_argument(
        '--input',
        required=True,
        help='Path to AiZynthFinder output.json'
    )

    parser.add_argument(
        '--output-directory',
        required=True,
        help='Directory where route exports will be saved.'
    )

    args = parser.parse_args()

    input_file = Path(args.input)
    output_dir = Path(args.output_directory)

    if not input_file.exists():

        raise FileNotFoundError(
            "AiZynthFinder JSON not found: {}".format(input_file)
        )

    output_dir.mkdir(parents=True, exist_ok=True)

    # ---------------------------------------------------------
    # Load AiZynthFinder JSON.
    # ---------------------------------------------------------

    with open(input_file, 'r') as f:
        data_json = json.load(f)

    try:

        trees_info = data_json['data'][0]['trees']

    except (KeyError, IndexError, TypeError):

        raise ValueError(
            "Could not find retrosynthesis routes in output.json"
        )

    if not trees_info:

        raise ValueError(
            "No retrosynthesis routes were found."
        )

    print("Found {} retrosynthesis routes.".format(len(trees_info)))

    # ---------------------------------------------------------
    # Export all routes.
    # ---------------------------------------------------------

    successful_routes = 0
    failed_routes = 0

    for route_idx, route in enumerate(trees_info, start=1):

        try:

            export_route(
                route,
                route_idx,
                output_dir
            )

            successful_routes += 1

        except Exception as e:

            failed_routes += 1

            print(
                "ERROR exporting route {}: {}".format(
                    route_idx,
                    e
                )
            )

            traceback.print_exc()

    # ---------------------------------------------------------
    # Final summary.
    # ---------------------------------------------------------

    print("\n============================================")
    print("AIZYNTHFINDER EXPORT SUMMARY")
    print("============================================")

    print("Total routes: {}".format(len(trees_info)))
    print("Successful routes: {}".format(successful_routes))
    print("Failed routes: {}".format(failed_routes))

    print("Output directory: {}".format(output_dir))

    print("============================================")


if __name__ == '__main__':

    main()