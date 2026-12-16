# -*- coding: utf-8 -*-

import csv
import json
import argparse
import traceback

from pathlib import Path
from rdkit import Chem
from rdkit.Chem import rdChemReactions
from aizynthfinder.reactiontree import ReactionTree


def extractMolecules(node, output=None, depth=0, isRoot=True):

    if output is None:
        output = []

    if node.get('type') == 'mol':

        children = node.get('children', [])

        if isRoot:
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

        nextDepth = depth + 1 if node.get('type') == 'reaction' else depth

        extractMolecules(
            child,
            output=output,
            depth=nextDepth,
            isRoot=False
        )

    return output


def exportSDF(molecules, outputFile, routeIdx):

    writer = Chem.SDWriter(str(outputFile))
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
                print("WARNING: Could not parse SMILES: {}".format(smiles))
                failed += 1
                continue

            mol.SetProp(
                '_Name',
                'Route{}_{}_{}'.format(routeIdx, molecule['role'], idx)
            )

            mol.SetProp('Route', str(routeIdx))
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
            exported, failed, outputFile
        )
    )

    return exported


def collectReactions(node, reactions=None, depth=1):

    if reactions is None:
        reactions = []

    if node.get('type') != 'mol':
        return reactions

    productSmiles = node.get('smiles')

    for reactionNode in node.get('children', []):

        if reactionNode.get('type') != 'reaction':
            continue

        metadata = reactionNode.get('metadata', {})

        reactants = [
            child.get('smiles')
            for child in reactionNode.get('children', [])
            if child.get('type') == 'mol' and child.get('smiles')
        ]

        reactions.append({
            'step': len(reactions) + 1,
            'depth': depth,
            'product': productSmiles,
            'reactants': reactants,
            'mapped_reaction_smiles': metadata.get(
                'mapped_reaction_smiles'
            ),
            'forward_smiles': None,
            'mapping_available': False
        })

        for child in reactionNode.get('children', []):

            if child.get('type') == 'mol':
                collectReactions(
                    child,
                    reactions=reactions,
                    depth=depth + 1
                )

    return reactions


def getForwardReaction(reactionInfo):

    mappedSmiles = reactionInfo.get('mapped_reaction_smiles')

    if mappedSmiles:

        product, separator, reactants = mappedSmiles.partition('>>')

        if separator and product and reactants:

            forwardSmiles = '{}>>{}'.format(reactants, product)

            reactionInfo['forward_smiles'] = forwardSmiles
            reactionInfo['mapping_available'] = True

            return forwardSmiles

    reactants = reactionInfo.get('reactants', [])
    product = reactionInfo.get('product')

    if reactants and product:

        forwardSmiles = '{}>>{}'.format(
            '.'.join(reactants),
            product
        )

        reactionInfo['forward_smiles'] = forwardSmiles
        reactionInfo['mapping_available'] = False

        return forwardSmiles

    raise ValueError(
        "Could not reconstruct reaction SMILES for step {}".format(
            reactionInfo.get('step')
        )
    )


def exportRXN(reactionSmiles, outputFile):

    reaction = rdChemReactions.ReactionFromSmarts(
        reactionSmiles,
        useSmiles=True
    )

    if reaction is None:
        raise ValueError(
            "RDKit could not parse reaction SMILES: {}".format(
                reactionSmiles
            )
        )

    reaction.Initialize()

    rxnBlock = rdChemReactions.ReactionToRxnBlock(reaction)

    with open(outputFile, 'w') as f:
        f.write(rxnBlock)

    return reaction


def exportReactionSummary(reactions, outputFile, routeIdx):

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

    with open(outputFile, 'w', newline='') as f:

        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()

        for reaction in reactions:

            writer.writerow({
                'route': routeIdx,
                'step': reaction.get('step'),
                'depth': reaction.get('depth'),
                'reactants': '.'.join(reaction.get('reactants', [])),
                'product': reaction.get('product'),
                'forward_reaction_smiles': reaction.get('forward_smiles'),
                'mapping_available': reaction.get('mapping_available'),
                'rxn_file': reaction.get('rxn_file'),
                'export_status': reaction.get('export_status')
            })


def exportRoute(route, routeIdx, outputDir):

    print("\nExporting route {}".format(routeIdx))

    outputDir = Path(outputDir)
    outputDir.mkdir(parents=True, exist_ok=True)

    pngFile = outputDir / 'Route{}.png'.format(routeIdx)

    try:
        tree = ReactionTree.from_dict(route)
        image = tree.to_image(show_all=True)
        image.save(str(pngFile))
        print("Route image saved: {}".format(pngFile))

    except Exception as e:
        print("WARNING: Could not generate route image: {}".format(e))
        traceback.print_exc()

    molecules = extractMolecules(route)

    targetCount = sum(
        1 for mol in molecules if mol['role'] == 'target'
    )
    intermediateCount = sum(
        1 for mol in molecules if mol['role'] == 'intermediate'
    )
    precursorCount = sum(
        1 for mol in molecules if mol['role'] == 'precursor'
    )

    print("Target molecules: {}".format(targetCount))
    print("Intermediate molecules: {}".format(intermediateCount))
    print("Terminal precursors: {}".format(precursorCount))

    sdfFile = outputDir / 'Route{}.sdf'.format(routeIdx)
    exportSDF(molecules, sdfFile, routeIdx)

    reactions = collectReactions(route)
    print("Total reactions: {}".format(len(reactions)))

    for reaction in reactions:

        step = reaction['step']

        rxnFile = outputDir / 'Route{}_Reaction{}.rxn'.format(
            routeIdx, step
        )

        try:
            reactionSmiles = getForwardReaction(reaction)
            exportRXN(reactionSmiles, rxnFile)

            reaction['rxn_file'] = rxnFile.name
            reaction['export_status'] = 'success'

            print("Reaction {} exported: {}".format(step, rxnFile))

        except Exception as e:
            reaction['rxn_file'] = None
            reaction['export_status'] = 'failed'

            print(
                "WARNING: Reaction {} could not be exported: {}".format(
                    step, e
                )
            )
            traceback.print_exc()

    csvFile = outputDir / 'Route{}_reactions.csv'.format(routeIdx)

    exportReactionSummary(reactions, csvFile, routeIdx)

    print("Route {} export completed.".format(routeIdx))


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
        dest='outputDirectory',
        required=True,
        help='Directory for route exports.'
    )

    args = parser.parse_args()

    inputFile = Path(args.input)
    outputDir = Path(args.outputDirectory)

    if not inputFile.exists():
        raise FileNotFoundError(
            "AiZynthFinder JSON not found: {}".format(inputFile)
        )

    outputDir.mkdir(parents=True, exist_ok=True)

    with open(inputFile, 'r') as f:
        dataJson = json.load(f)

    try:
        treesInfo = dataJson['data'][0]['trees']

    except (KeyError, IndexError, TypeError):
        raise ValueError(
            "Could not find retrosynthesis routes in output.json"
        )

    if not treesInfo:
        raise ValueError("No retrosynthesis routes were found.")

    print("Found {} retrosynthesis routes.".format(len(treesInfo)))

    successfulRoutes = 0
    failedRoutes = 0

    for routeIdx, route in enumerate(treesInfo, start=1):

        try:
            exportRoute(route, routeIdx, outputDir)
            successfulRoutes += 1

        except Exception as e:
            failedRoutes += 1

            print(
                "ERROR exporting route {}: {}".format(routeIdx, e)
            )
            traceback.print_exc()

    print("\nAIZYNTHFINDER EXPORT SUMMARY")
    print("Total routes: {}".format(len(treesInfo)))
    print("Successful routes: {}".format(successfulRoutes))
    print("Failed routes: {}".format(failedRoutes))
    print("Output directory: {}".format(outputDir))


if __name__ == '__main__':
    main()