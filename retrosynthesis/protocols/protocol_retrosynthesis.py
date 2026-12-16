################ VERÓNICA GAMO PAREJO ##############################

# General imports
import gzip
import json
import os
import shutil
import csv
import re
from urllib.request import urlopen

# Specific imports
from pyworkflow.protocol.params import PointerParam, STEPS_PARALLEL, StringParam
from pyworkflow.utils.path import cleanPath
from pwem.protocols import EMProtocol

from pwchem.utils import *
from pwchem.constants import RDKIT_DIC
from pwchem.objects import SmallMolecule, SetOfSmallMolecules

from retrosynthesis.constants import AIZYNTHFINDER_DIC
from retrosynthesis import Plugin


class ProtChemAiZynthFinder(EMProtocol):

    """
    Performs retrosynthetic analysis of a selected small molecule using
    AiZynthFinder and generates terminal precursor and intermediate
    molecules for each predicted synthesis route.
    """

    _label = 'AiZynthFinder'

    def __init__(self, **kwargs):
        EMProtocol.__init__(self, **kwargs)
        self.stepsExecutionMode = STEPS_PARALLEL

    def _defineParams(self, form):

        form.addSection(label='Input')

        form.addParam(
            'inputSet',
            PointerParam,
            pointerClass="SetOfSmallMolecules",
            label='Set of molecules: ',
            allowsNull=False,
            help='Select the set of small molecules for retrosynthesis.'
        )

        form.addParam(
            'inputLigand',
            StringParam,
            label='Selected ligand: ',
            help='Specific ligand for the retrosynthesis.'
        )

    def _insertAllSteps(self):
        self._insertFunctionStep('identifyStep')
        self._insertFunctionStep('createOutputStep')

    def identifyStep(self):
        myLigand = str(self.inputLigand)
        ligand_file = None

        for mol in self.inputSet.get():
            if str(mol.getMolName()) in myLigand:
                ligand_file = mol.getFileName()
                break

        if not ligand_file:
            raise ValueError("No ligand file provided.")

        ligand_smiles = self.getSMI(ligand_file, 1)
        print("SMILES for retrosynthesis:", ligand_smiles)
        self.runAiZynthFinder(ligand_smiles)

    def getSMI(self, mol, nt):
        """Generate a SMILES representation from a molecule file."""

        fnSmall = os.path.abspath(mol)
        fnRoot, ext = os.path.splitext(os.path.basename(fnSmall))

        if ext == '.smi':
            fnOut = fnSmall
        else:
            outDir = os.path.abspath(self._getExtraPath())
            fnOut = os.path.abspath(
                self._getExtraPath(fnRoot + '.smi')
            )

            args = (
                ' -i "{}" -of smi -o "{}" --outputDir "{}" -nt {}'
            ).format(fnSmall, fnOut, outDir, nt)

            Plugin.runScript(
                self,
                'rdkit_IO.py',
                args,
                env=RDKIT_DIC,
                cwd=outDir
            )

        return self.parseSMI(fnOut)

    def parseSMI(self, smiFile):
        smi = None

        with open(smiFile) as f:
            for line in f:
                smi = line.split()[0].strip()
                if smi.lower() != 'smiles':
                    break

        return smi

    def runAiZynthFinder(self, smi):

        # SAVE SMILES TO TXT FILE
        smiles_file = self._getExtraPath("smiles.txt")

        with open(smiles_file, 'w') as f:
            f.write(smi)
            print("SMILES {} saved to {}".format(smi, smiles_file))

        # RUN AIZYNTHFINDER
        relative_dir = Plugin.getHome()
        absolute_dir = os.path.join(relative_dir, "config.yml")

        args = '--config {} --smiles {}'.format(
            absolute_dir,
            os.path.abspath(smiles_file)
        )

        Plugin.runAIZYNTH(
            "aizynthcli",
            args,
            cwd=os.path.abspath(self._getExtraPath())
        )

        # DECOMPRESS JSON FILE
        fnJson = self._getExtraPath("output.json.gz")

        if not os.path.exists(fnJson):
            raise Exception("Output JSON not found: {}".format(fnJson))

        with gzip.open(fnJson, 'rb') as f_in:
            with open(self._getExtraPath("output.json"), 'wb') as f_out:
                shutil.copyfileobj(f_in, f_out)

        outDir = os.path.abspath(self._getExtraPath())
        jsonPath = os.path.abspath(self._getExtraPath("output.json"))

        args = '{} {}'.format(jsonPath, outDir)
        scriptPath = Plugin.getScriptsPath()

        Plugin.runScript(
            self,
            "retrosynthesis_script.py",
            args,
            env=AIZYNTHFINDER_DIC,
            cwd=None,
            scriptDir=scriptPath
        )

        # EXPORT ROUTES
        export_dir = os.path.abspath(
            self._getExtraPath("route_exports")
        )
        os.makedirs(export_dir, exist_ok=True)

        export_args = (
            '--input "{}" '
            '--output-directory "{}"'
        ).format(jsonPath, export_dir)

        Plugin.runScript(
            self,
            "export_aizynth_routes.py",
            export_args,
            env=AIZYNTHFINDER_DIC,
            cwd=export_dir,
            scriptDir=scriptPath
        )

        print("\nAiZynthFinder route exports saved:")
        print(export_dir)

        cleanPath(fnJson)

    def createOutputStep(self):

        file_path = self._getExtraPath("output.json")

        try:
            with open(file_path, 'r') as f:
                data_json = json.load(f)

            trees_info = data_json['data'][0]['trees']

        except FileNotFoundError:
            raise Exception("AiZynthFinder output.json was not found.")

        except (KeyError, IndexError) as e:
            raise Exception(
                "Could not find retrosynthesis routes in output.json: {}".format(e)
            )

        # Extract terminal precursors and intermediate molecules in one pass.
        def extractRouteMolecules(node, is_root=True):

            precursors = []
            intermediates = []

            if node.get('type') == 'mol':

                smiles = node.get('smiles')
                children = node.get('children', [])

                if smiles:
                    molecule = {
                        'smiles': smiles,
                        'in_stock': node.get('in_stock', False)
                    }

                    if not children:
                        precursors.append(molecule)

                    elif not is_root:
                        intermediates.append(molecule)

            for child in node.get('children', []):

                child_precursors, child_intermediates = (
                    extractRouteMolecules(child, is_root=False)
                )

                precursors.extend(child_precursors)
                intermediates.extend(child_intermediates)

            return precursors, intermediates

        # Initialize output containers.
        route_outputs = {}
        routes_summary = []

        # Process each retrosynthesis route independently.
        for route_idx, route in enumerate(trees_info, start=1):

            # 1. EXTRACT PRECURSORS AND INTERMEDIATES
            precursors, intermediates = extractRouteMolecules(route)

            if not precursors:
                print(
                    "Route {} has no terminal precursors.".format(route_idx)
                )
                continue

            # Remove duplicate intermediate SMILES.
            unique_intermediates = {}

            for mol in intermediates:
                unique_intermediates[mol['smiles']] = mol

            intermediates = list(unique_intermediates.values())

            # 2. ROUTE INFORMATION
            scores = route.get('scores', {})
            metadata = route.get('metadata', {})

            is_solved = metadata.get('is_solved', False)
            score = scores.get('state score', None)
            number_of_reactions = scores.get(
                'number of reactions',
                None
            )

            precursors_in_stock = sum(
                1 for p in precursors if p['in_stock']
            )

            precursors_not_in_stock = (
                len(precursors) - precursors_in_stock
            )

            intermediates_in_stock = sum(
                1 for mol in intermediates if mol['in_stock']
            )

            # 3. SAVE ROUTE INFORMATION
            route_info = {
                'route': route_idx,
                'solved': is_solved,
                'score': score,
                'reactions': number_of_reactions,
                'precursors': len(precursors),
                'precursors_in_stock': precursors_in_stock,
                'precursors_not_in_stock': precursors_not_in_stock,
                'precursor_smiles': [
                    p['smiles'] for p in precursors
                ],
                'intermediates': len(intermediates),
                'intermediates_in_stock': intermediates_in_stock,
                'intermediate_smiles': [
                    mol['smiles'] for mol in intermediates
                ]
            }

            routes_summary.append(route_info)

            print(
                "\n================ ROUTE {} ================".format(route_idx)
            )

            print("Solved: {}".format(is_solved))
            print("Score: {}".format(score))
            print("Number of reactions: {}".format(number_of_reactions))
            print("Terminal precursors: {}".format(len(precursors)))
            print("Precursors in stock: {}".format(precursors_in_stock))
            print(
                "Precursors not in stock: {}".format(
                    precursors_not_in_stock
                )
            )
            print("Intermediate molecules: {}".format(len(intermediates)))
            print(
                "Intermediates in stock: {}".format(
                    intermediates_in_stock
                )
            )

            # 4. GENERATE TERMINAL PRECURSOR MOLECULE SET
            outputRoute = self.createMoleculeSet(
                precursors,
                route_idx,
                'Precursor'
            )

            route_name = 'outputRoute{}'.format(route_idx)
            route_outputs[route_name] = outputRoute

            # 5. GENERATE INTERMEDIATE MOLECULE SET
            outputIntermediates = self.createMoleculeSet(
                intermediates,
                route_idx,
                'Intermediate'
            )

            intermediate_name = (
                'outputRoute{}Intermediates'.format(route_idx)
            )

            route_outputs[intermediate_name] = outputIntermediates

        # REGISTER ALL OUTPUTS
        if not route_outputs:
            raise Exception(
                "No retrosynthesis routes with terminal precursors were found."
            )

        self._defineOutputs(**route_outputs)

        # SAVE ROUTE STATISTICS
        self.saveRoutesSummary(routes_summary)

        print("\nRoute summary saved:")
        print(self._getExtraPath("routes_summary.json"))
        print(self._getPath("routes_summary.csv"))

    def createMoleculeSet(self, molecules, route_idx, molecule_type):
        """Create a SetOfSmallMolecules for precursors or intermediates."""

        suffix = (
            'Route{}'.format(route_idx)
            if molecule_type == 'Precursor'
            else 'Route{}Intermediates'.format(route_idx)
        )

        molecule_set = SetOfSmallMolecules().create(
            outputPath=self._getPath(),
            suffix=suffix
        )

        output_dir = os.path.abspath(self._getExtraPath())
        script_dir = Plugin.getScriptsPath()

        for molecule_idx, molecule in enumerate(molecules, start=1):

            smiles = molecule['smiles']

            file_name = 'Route{}_{}{}'.format(
                route_idx,
                molecule_type,
                molecule_idx
            )

            sdf_filename = os.path.abspath(
                self._getExtraPath(file_name + '.sdf')
            )

            args = (
                '--smiles "{}" --output-directory "{}" --filename "{}"'
            ).format(smiles, output_dir, file_name)

            Plugin.runScript(
                self,
                'convert_smiles_to_sdf_script.py',
                args,
                env=AIZYNTHFINDER_DIC,
                cwd=None,
                scriptDir=script_dir
            )

            # Retrieve molecule name from PubChem.
            cid, link = self.getCIDFromSmiles(smiles)
            name = self.getMainNameFromCID(cid) if cid else None

            name = name.lower() if name else smiles
            display_name = self.getSafeMoleculeName(name)

            small_molecule = SmallMolecule(
                smallMolFilename=sdf_filename
            )

            small_molecule.setMolName(display_name)
            molecule_set.append(small_molecule)

            print(
                '{} {}: {} | {} | SMILES: {}'.format(
                    molecule_type,
                    molecule_idx,
                    display_name,
                    link,
                    smiles
                )
            )

        molecule_set.updateMolClass()

        return molecule_set

    def getCIDFromSmiles(self, smi):

        url = (
            "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/"
            "smiles/{}/cids/TXT"
        ).format(smi)

        try:
            with urlopen(url) as response:
                cid = response.read().decode('utf-8').split()[0]

        except Exception:
            cid = None

        return cid, url

    def getMainNameFromCID(self, cid):

        url = (
            "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/"
            "cid/{}/synonyms/TXT"
        ).format(cid)

        try:
            with urlopen(url) as response:
                synonyms = response.read().decode('utf-8').strip().split('\n')

            main_name = synonyms[0].strip() if synonyms else None

        except Exception:
            main_name = None

        return main_name

    def saveRoutesSummary(self, routes_summary):
        """Save retrosynthesis route statistics in JSON and CSV formats."""

        # JSON
        json_file = self._getExtraPath("routes_summary.json")

        with open(json_file, 'w') as f:
            json.dump(routes_summary, f, indent=4)

        # CSV
        csv_file = self._getPath("routes_summary.csv")

        fields = [
            'route',
            'solved',
            'score',
            'reactions',
            'precursors',
            'precursors_in_stock',
            'precursors_not_in_stock',
            'precursor_smiles',
            'intermediates',
            'intermediates_in_stock',
            'intermediate_smiles'
        ]

        with open(csv_file, 'w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=fields)
            writer.writeheader()

            for route in routes_summary:

                row = {
                    field: route.get(field)
                    for field in fields
                }

                row['precursor_smiles'] = '; '.join(
                    route.get('precursor_smiles', [])
                )

                row['intermediate_smiles'] = '; '.join(
                    route.get('intermediate_smiles', [])
                )

                writer.writerow(row)

    def getSafeMoleculeName(self, name):
        """Replace characters that can cause problems in PyMOL object names."""

        name = re.sub(r'[^a-zA-Z0-9_-]', '_', name)
        name = re.sub(r'_+', '_', name)

        return name.strip('_')

    # INFO FUNCTIONS
    def _methods(self):
        return []

    def _validate(self):
        return []

    def _warnings(self):
        return []

    def _summary(self):
        """Display retrosynthesis statistics in the Scipion Summary tab."""

        summary_file = self._getExtraPath("routes_summary.json")

        if not os.path.exists(summary_file):
            return ["Retrosynthesis route summary is not available yet."]

        with open(summary_file, 'r') as f:
            routes_summary = json.load(f)

        if not routes_summary:
            return ["No retrosynthesis routes were found."]

        total_routes = len(routes_summary)

        summary = [
            "Total routes: {}".format(total_routes),
            "Route details:"
        ]

        for route in routes_summary:

            summary.append("")

            summary.append(
                "Route {}: {}".format(
                    route['route'],
                    "Solved" if route['solved'] else "Unsolved"
                )
            )

            summary.append("  Score: {}".format(route['score']))
            summary.append("  Reaction steps: {}".format(route['reactions']))
            summary.append(
                "  Terminal precursors: {}".format(route['precursors'])
            )

            summary.append(
                "  Precursors in stock: {}".format(
                    route['precursors_in_stock']
                )
            )

            summary.append(
                "  Precursors not in stock: {}".format(
                    route['precursors_not_in_stock']
                )
            )

            summary.append(
                "  Intermediate molecules: {}".format(
                    route['intermediates']
                )
            )

            summary.append(
                "  Intermediates in stock: {}".format(
                    route['intermediates_in_stock']
                )
            )

        summary.extend([
            "",
            "Detailed route information:",
            "  routes_summary.json",
            "  routes_summary.csv"
        ])

        return summary