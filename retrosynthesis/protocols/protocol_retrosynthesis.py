################ VERÓNICA GAMO PAREJO ##############################

# General imports
import gzip, json, os, shutil, csv, re
from urllib.request import urlopen

# Specific imports
from pyworkflow.protocol.params import PointerParam, STEPS_PARALLEL, StringParam
from pyworkflow.utils.path import moveFile, cleanPath
from pwem.protocols import EMProtocol

from pwchem.utils import *
from pwchem.constants import RDKIT_DIC
from pwchem.objects import SmallMolecule, SetOfSmallMolecules

from retrosynthesis.constants import AIZYNTHFINDER_DIC
from retrosynthesis import Plugin

class ProtChemAiZynthFinder(EMProtocol):

    """
        Performs retrosynthetic analysis of a selected small molecule using
        AiZynthFinder and generates the terminal precursor molecules for each
        predicted synthesis route.

        The protocol identifies a target molecule from an input
        SetOfSmallMolecules, obtains its SMILES representation, and runs
        AiZynthFinder to explore possible retrosynthetic pathways. The
        resulting synthesis trees are processed to extract terminal precursor
        molecules, together with route-level information such as solution
        status, score, number of reactions, and precursor availability in
        stock.

        Each retrosynthesis route is exported as an independent
        SetOfSmallMolecules containing its terminal precursors. Route statistics
        are also saved in JSON and CSV files for further inspection and
        comparison.

        Workflow
        --------
        1. Receive a SetOfSmallMolecules containing the candidate target
           molecules.
        2. Identify the target ligand by matching the selected ligand name
           against the molecule names in the input set.
        3. Obtain the SMILES representation of the selected molecule. If the
           input molecule is not already in SMILES format, convert it using
           RDKit.
        4. Save the target SMILES to a text file.
        5. Execute AiZynthFinder using the configured retrosynthesis settings.
        6. Decompress the generated JSON output.
        7. Process the retrosynthesis trees and extract terminal precursor
           molecules independently for each route.
        8. Retrieve route-level information, including solution status, score,
           number of reactions, and precursor availability.
        9. Convert each terminal precursor SMILES into an individual SDF file.
        10. Attempt to retrieve precursor identifiers and names from PubChem.
        11. Create an independent SetOfSmallMolecules for each retrosynthesis
            route.
        12. Register all route-specific molecule sets as protocol outputs.
        13. Save the route statistics in JSON and CSV formats for inspection
            and comparison.

        Input
        -----
        - inputSet:
            SetOfSmallMolecules containing the candidate target molecules.

            The protocol searches this collection to identify the molecule
            selected for retrosynthetic analysis.

        - inputLigand:
            Name of the target ligand to analyze.

            The protocol identifies the first molecule whose name matches the
            selected ligand string.

        Retrosynthesis
        ---------------
        AiZynthFinder is used to explore possible retrosynthetic pathways for
        the selected target molecule.

        The target structure is represented as a SMILES string and passed to
        the AiZynthFinder command-line interface using the plugin's configured
        ``config.yml`` file.

        The resulting JSON contains the retrosynthesis trees and associated
        route information.

        Route Processing
        ----------------
        Each retrosynthesis tree is processed independently to identify its
        terminal precursor molecules.

        A terminal precursor is defined as a molecule node without children
        in the retrosynthesis tree. For each route, the protocol collects:

        - Route:
            Index identifying the retrosynthesis route.

        - Solved:
            Indicates whether AiZynthFinder considers the route solved,
            according to the route metadata.

        - Score:
            State score reported by AiZynthFinder.

        - Reactions:
            Number of reaction steps reported for the route.

        - Precursors:
            Total number of terminal precursor molecules in the route.

        - Precursors in stock:
            Number of terminal precursors identified as available in stock.

        - Precursors not in stock:
            Number of terminal precursors not identified as available in stock.

        - Precursor SMILES:
            SMILES representations of all terminal precursors belonging to
            the route.

        Precursor Molecule Generation
        -----------------------------
        Each terminal precursor is converted from SMILES to an individual
        SDF file.

        The protocol attempts to retrieve the PubChem Compound Identifier
        (CID) and a primary name for each precursor using the PubChem PUG REST
        service.

        When a name is successfully retrieved, it is used as the molecule
        display name after sanitizing characters that could cause problems in
        molecular visualization tools.

        If no name is available, the precursor SMILES is used as the fallback
        display name.

        Output
        ------
        - outputRoute1, outputRoute2, ...:
            Independent SetOfSmallMolecules objects, one for each
            retrosynthesis route containing at least one terminal precursor.

            Each set contains the terminal precursor molecules generated from
            that route. Molecules are stored in SDF format and include their
            assigned display names.

        - routes_summary.json:
            Detailed route statistics saved in the protocol extra directory.

            Contains the route index, solution status, score, number of
            reactions, number of terminal precursors, stock availability
            counts, and precursor SMILES.

        - routes_summary.csv:
            Tabular version of the route statistics, saved in the protocol
            working directory.

            The precursor SMILES for each route are stored as a
            semicolon-separated list.

        Summary
        -------
        The protocol reports:

        - Total number of retrosynthesis routes.
        - Solution status of each route.
        - Route score.
        - Number of reaction steps.
        - Number of terminal precursors.
        - Number of precursors available in stock.
        - Number of precursors not available in stock.

        Detailed route statistics are available in the generated JSON and CSV
        files.

        Use Cases
        ---------
        - Exploring possible synthetic pathways for a target molecule
        - Identifying terminal building blocks for a retrosynthetic route
        - Comparing alternative retrosynthesis routes
        - Prioritizing routes based on solution status and route scores
        - Evaluating the availability of terminal precursors in stock
        - Supporting the selection of candidate compounds for chemical
          synthesis
        - Generating precursor molecule sets for downstream analysis

        Notes
        -----
        The protocol processes one selected target molecule per execution,
        even though the input is provided as a SetOfSmallMolecules.

        The selected ligand name must match a molecule name in the input set.
        The first matching molecule is used.

        AiZynthFinder configuration is obtained from the plugin installation.
        The retrosynthesis results therefore depend on the configured models,
        stock information, and search settings.

        A route is only exported when at least one terminal precursor with a
        valid SMILES representation is found. Routes without terminal
        precursors are skipped.

        The protocol generates a separate SetOfSmallMolecules for each
        retrosynthesis route. These outputs represent alternative synthetic
        pathways and should be evaluated independently.

        PubChem name and CID retrieval is optional. If the service cannot
        identify a precursor or is unavailable, the protocol falls back to
        using its SMILES representation as the molecule name.

        Stock availability is taken from the ``in_stock`` property reported
        for each terminal precursor by AiZynthFinder. It should not be
        interpreted as a real-time verification of commercial availability.

        The protocol raises an error if the AiZynthFinder JSON output is
        missing, cannot be parsed, or contains no usable retrosynthesis
        routes.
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

        ligandName = str(self.inputLigand)
        ligandFile = None

        for mol in self.inputSet.get():
            if str(mol.getMolName()) in ligandName:
                ligandFile = mol.getFileName()
                break

        if not ligandFile:
            raise ValueError("No ligand file provided.")

        ligandSmiles = self.getSMI(ligandFile, 1)
        print("SMILES for retrosynthesis:", ligandSmiles)

        self.runAiZynthFinder(ligandSmiles)

    def getSMI(self, mol, numThreads):

        smallFile = os.path.abspath(mol)
        fileRoot, ext = os.path.splitext(os.path.basename(smallFile))

        if ext == '.smi':
            outputFile = smallFile
        else:
            outputDir = os.path.abspath(self._getExtraPath())
            outputFile = os.path.abspath(
                self._getExtraPath(fileRoot + '.smi')
            )

            args = (
                ' -i "{}" -of smi -o "{}" --outputDir "{}" -nt {}'
            ).format(smallFile, outputFile, outputDir, numThreads)

            Plugin.runScript(
                self,
                'rdkit_IO.py',
                args,
                env=RDKIT_DIC,
                cwd=outputDir
            )

        return self.parseSMI(outputFile)

    def parseSMI(self, smiFile):

        smiles = None

        with open(smiFile) as f:
            for line in f:
                smiles = line.split()[0].strip()
                if smiles.lower() != 'smiles':
                    break

        if not smiles:
            raise ValueError("Could not read SMILES from file: {}".format(smiFile))

        return smiles

    def runAiZynthFinder(self, smiles):

        smilesFile = self._getExtraPath("smiles.txt")

        with open(smilesFile, 'w') as f:
            f.write(smiles)

        configFile = os.path.join(Plugin.getHome(), "config.yml")

        args = '--config {} --smiles {}'.format(
            configFile,
            os.path.abspath(smilesFile)
        )

        Plugin.runAIZYNTH(
            "aizynthcli",
            args,
            cwd=os.path.abspath(self._getExtraPath())
        )

        gzFile = self._getExtraPath("output.json.gz")

        if not os.path.exists(gzFile):
            raise Exception("Output JSON not found: {}".format(gzFile))

        jsonFile = self._getExtraPath("output.json")

        with gzip.open(gzFile, 'rb') as inputFile:
            with open(jsonFile, 'wb') as outputFile:
                shutil.copyfileobj(inputFile, outputFile)

        outputDir = os.path.abspath(self._getExtraPath())
        scriptPath = Plugin.getScriptsPath()

        args = '{} {}'.format(
            os.path.abspath(jsonFile),
            outputDir
        )

        Plugin.runScript(
            self,
            "retrosynthesis_script.py",
            args,
            env=AIZYNTHFINDER_DIC,
            cwd=None,
            scriptDir=scriptPath
        )

        exportDir = os.path.abspath(
            self._getExtraPath("route_exports")
        )
        os.makedirs(exportDir, exist_ok=True)

        exportArgs = (
            '--input "{}" --output-directory "{}"'
        ).format(os.path.abspath(jsonFile), exportDir)

        Plugin.runScript(
            self,
            "export_aizynth_routes.py",
            exportArgs,
            env=AIZYNTHFINDER_DIC,
            cwd=exportDir,
            scriptDir=scriptPath
        )

        print("\nAiZynthFinder route exports saved:")
        print(exportDir)

        cleanPath(gzFile)

    def createOutputStep(self):

        jsonFile = self._getExtraPath("output.json")

        try:
            with open(jsonFile, 'r') as f:
                dataJson = json.load(f)

            treesInfo = dataJson['data'][0]['trees']

        except FileNotFoundError:
            raise Exception("AiZynthFinder output.json was not found.")

        except (KeyError, IndexError, TypeError) as e:
            raise Exception(
                "Could not find retrosynthesis routes in output.json: {}".format(e)
            )

        def extractRouteMolecules(node, isRoot=True):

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
                    elif not isRoot:
                        intermediates.append(molecule)

            for child in node.get('children', []):
                childPrecursors, childIntermediates = extractRouteMolecules(
                    child,
                    isRoot=False
                )

                precursors.extend(childPrecursors)
                intermediates.extend(childIntermediates)

            return precursors, intermediates

        routeOutputs = {}
        routesSummary = []

        for routeIdx, route in enumerate(treesInfo, start=1):

            precursors, intermediates = extractRouteMolecules(route)

            if not precursors:
                print("Route {} has no terminal precursors.".format(routeIdx))
                continue

            uniqueIntermediates = {
                mol['smiles']: mol for mol in intermediates
            }
            intermediates = list(uniqueIntermediates.values())

            scores = route.get('scores', {})
            metadata = route.get('metadata', {})

            isSolved = metadata.get('is_solved', False)
            score = scores.get('state score')
            numReactions = scores.get('number of reactions')

            precursorsInStock = sum(
                1 for mol in precursors if mol['in_stock']
            )
            precursorsNotInStock = len(precursors) - precursorsInStock

            intermediatesInStock = sum(
                1 for mol in intermediates if mol['in_stock']
            )

            routeInfo = {
                'route': routeIdx,
                'solved': isSolved,
                'score': score,
                'reactions': numReactions,
                'precursors': len(precursors),
                'precursors_in_stock': precursorsInStock,
                'precursors_not_in_stock': precursorsNotInStock,
                'precursor_smiles': [
                    mol['smiles'] for mol in precursors
                ],
                'intermediates': len(intermediates),
                'intermediates_in_stock': intermediatesInStock,
                'intermediate_smiles': [
                    mol['smiles'] for mol in intermediates
                ]
            }

            routesSummary.append(routeInfo)

            print("\n================ ROUTE {} ================".format(routeIdx))
            print("Solved: {}".format(isSolved))
            print("Score: {}".format(score))
            print("Number of reactions: {}".format(numReactions))
            print("Terminal precursors: {}".format(len(precursors)))
            print("Precursors in stock: {}".format(precursorsInStock))
            print("Precursors not in stock: {}".format(precursorsNotInStock))
            print("Intermediate molecules: {}".format(len(intermediates)))
            print("Intermediates in stock: {}".format(intermediatesInStock))

            outputPrecursors = self.createMoleculeSet(
                precursors,
                routeIdx,
                'Precursor'
            )

            routeOutputs['outputRoute{}'.format(routeIdx)] = outputPrecursors

            outputIntermediates = self.createMoleculeSet(
                intermediates,
                routeIdx,
                'Intermediate'
            )

            routeOutputs[
                'outputRoute{}Intermediates'.format(routeIdx)
            ] = outputIntermediates

        if not routeOutputs:
            raise Exception(
                "No retrosynthesis routes with terminal precursors were found."
            )

        self._defineOutputs(**routeOutputs)
        self.saveRoutesSummary(routesSummary)

        print("\nRoute summary saved:")
        print(self._getExtraPath("routes_summary.json"))
        print(self._getPath("routes_summary.csv"))

    def createMoleculeSet(self, molecules, routeIdx, moleculeType):

        suffix = (
            'Route{}'.format(routeIdx)
            if moleculeType == 'Precursor'
            else 'Route{}Intermediates'.format(routeIdx)
        )

        moleculeSet = SetOfSmallMolecules().create(
            outputPath=self._getPath(),
            suffix=suffix
        )

        outputDir = os.path.abspath(self._getExtraPath())
        scriptDir = Plugin.getScriptsPath()

        for molIdx, molecule in enumerate(molecules, start=1):
            smiles = molecule['smiles']
            fileName = 'Route{}_{}{}'.format(
                routeIdx,
                moleculeType,
                molIdx
            )

            sdfFile = os.path.abspath(
                self._getExtraPath(fileName + '.sdf')
            )

            args = (
                '--smiles "{}" --output-directory "{}" --filename "{}"'
            ).format(smiles, outputDir, fileName)

            Plugin.runScript(
                self,
                'convert_smiles_to_sdf_script.py',
                args,
                env=AIZYNTHFINDER_DIC,
                cwd=None,
                scriptDir=scriptDir
            )

            cid, link = self.getCIDFromSmiles(smiles)
            name = self.getMainNameFromCID(cid) if cid else None

            displayName = self.getSafeMoleculeName(
                name.lower() if name else smiles
            )

            smallMolecule = SmallMolecule(
                smallMolFilename=sdfFile
            )

            smallMolecule.setMolName(displayName)
            moleculeSet.append(smallMolecule)

            print(
                '{} {}: {} | {} | SMILES: {}'.format(
                    moleculeType,
                    molIdx,
                    displayName,
                    link,
                    smiles
                )
            )

        moleculeSet.updateMolClass()

        return moleculeSet

    def getCIDFromSmiles(self, smiles):

        url = (
            "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/"
            "smiles/{}/cids/TXT"
        ).format(smiles)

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

            mainName = synonyms[0].strip() if synonyms else None

        except Exception:
            mainName = None

        return mainName

    def saveRoutesSummary(self, routesSummary):

        jsonFile = self._getExtraPath("routes_summary.json")

        with open(jsonFile, 'w') as f:
            json.dump(routesSummary, f, indent=4)

        csvFile = self._getPath("routes_summary.csv")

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

        with open(csvFile, 'w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=fields)
            writer.writeheader()

            for route in routesSummary:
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

        name = re.sub(r'[^a-zA-Z0-9_-]', '_', name)
        name = re.sub(r'_+', '_', name)

        return name.strip('_')

    def _methods(self):
        return []

    def _validate(self):
        return []

    def _warnings(self):
        return []

    def _summary(self):

        summaryFile = self._getExtraPath("routes_summary.json")

        if not os.path.exists(summaryFile):
            return ["Retrosynthesis route summary is not available yet."]

        with open(summaryFile, 'r') as f:
            routesSummary = json.load(f)

        if not routesSummary:
            return ["No retrosynthesis routes were found."]

        summary = [
            "Total routes: {}".format(len(routesSummary)),
            "Route details:"
        ]

        for route in routesSummary:
            summary.append("")

            summary.append(
                "Route {}: {}".format(
                    route['route'],
                    "Solved" if route['solved'] else "Unsolved"
                )
            )

            summary.append("  Score: {}".format(route['score']))
            summary.append("  Reaction steps: {}".format(route['reactions']))
            summary.append("  Terminal precursors: {}".format(route['precursors']))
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
