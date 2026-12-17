# -*- coding: utf-8 -*-

import os
import json
import re
import subprocess

import pyworkflow.viewer as pwviewer
import pyworkflow.utils as pwutils
from pyworkflow.protocol import params

from pwchem import Plugin as pwchemPlugin
from pwchem.constants import OPENBABEL_DIC

from retrosynthesis.protocols.protocol_retrosynthesis import ProtChemAiZynthFinder


class ProtChemAiZynthFinderViewer(pwviewer.ProtocolViewer):

    _label = 'Retrosynthesis Viewer'
    _targets = [ProtChemAiZynthFinder]
    _environments = [pwviewer.DESKTOP_TKINTER]

    def _defineParams(self, form):

        form.addSection(label='Retrosynthesis routes')

        form.addParam(
            'selectedRoute',
            params.EnumParam,
            choices=self.getRouteChoices(),
            default=0,
            label='Select route:',
            help='Select a retrosynthesis route to inspect.'
        )

        form.addParam(
            'showRoute',
            params.LabelParam,
            label='Open route PNG:'
        )

        form.addParam(
            'showRouteInfo',
            params.LabelParam,
            label='Show route information:'
        )

        form.addParam(
            'showPrecursors',
            params.LabelParam,
            label='Open precursor molecules in PyMOL:'
        )

        form.addParam(
            'showIntermediates',
            params.LabelParam,
            label='Open intermediate molecules in PyMOL:'
        )

    def getRoutesSummary(self):

        summaryFile = self.protocol._getExtraPath('routes_summary.json')

        if not os.path.exists(summaryFile):
            return []

        with open(summaryFile, 'r') as f:
            return json.load(f)

    def getRouteChoices(self):

        routes = self.getRoutesSummary()

        if not routes:
            return ['No routes available']

        choices = []

        for route in routes:

            status = 'Solved' if route.get('solved', False) else 'Unsolved'

            choices.append(
                'Route {} ({}, score: {})'.format(
                    route['route'],
                    status,
                    route.get('score', 'N/A')
                )
            )

        return choices

    def getSelectedRoute(self):

        routes = self.getRoutesSummary()

        if not routes:
            raise ValueError('No retrosynthesis routes are available.')

        selectedIdx = self.selectedRoute.get()

        if selectedIdx is None or selectedIdx < 0 or selectedIdx >= len(routes):
            raise ValueError('Invalid route selection.')

        return routes[selectedIdx]['route']

    def getSelectedRouteInfo(self):

        routeIdx = self.getSelectedRoute()

        for route in self.getRoutesSummary():
            if route['route'] == routeIdx:
                return route

        raise ValueError(
            'Information for Route {} was not found.'.format(routeIdx)
        )

    def _getVisualizeDict(self):

        return {
            'showRoute': self._showRoute,
            'showRouteInfo': self._showRouteInfo,
            'showPrecursors': self._showPrecursors,
            'showIntermediates': self._showIntermediates
        }

    def _showRoute(self, paramName=None):

        routeIdx = self.getSelectedRoute()

        imageFile = self.protocol._getExtraPath(
            'route{:03d}.png'.format(routeIdx - 1)
        )

        if not os.path.exists(imageFile):
            raise FileNotFoundError(
                'Route image not found: {}'.format(imageFile)
            )

        subprocess.Popen(['xdg-open', imageFile])

    def _showRouteInfo(self, paramName=None):

        import tkinter as tk
        from tkinter import ttk

        route = self.getSelectedRouteInfo()
        routeIdx = route['route']

        status = 'Solved' if route.get('solved', False) else 'Unsolved'

        info = [
            'Status: {}'.format(status),
            'Score: {}'.format(route.get('score', 'N/A')),
            'Reaction steps: {}'.format(route.get('reactions', 'N/A')),
            '',
            'TERMINAL PRECURSORS',
            'Number: {}'.format(route.get('precursors', 0)),
            'In stock: {}'.format(route.get('precursors_in_stock', 0)),
            'Not in stock: {}'.format(route.get('precursors_not_in_stock', 0)),
            '',
            'INTERMEDIATE MOLECULES',
            'Number: {}'.format(route.get('intermediates', 0)),
            'In stock: {}'.format(route.get('intermediates_in_stock', 0)),
            '',
            'PRECURSOR SMILES:',
            ''
        ]

        info.extend(route.get('precursor_smiles', []))
        info.extend(['', 'INTERMEDIATE SMILES:', ''])
        info.extend(route.get('intermediate_smiles', []))

        popup = tk.Toplevel()
        popup.title('Route {} - Information'.format(routeIdx))
        popup.geometry('750x550')
        popup.minsize(500, 300)

        frame = ttk.Frame(popup, padding=10)
        frame.pack(fill='both', expand=True)

        ttk.Label(
            frame,
            text='Retrosynthesis Route {}'.format(routeIdx),
            font=('TkDefaultFont', 14, 'bold')
        ).pack(anchor='w', pady=(0, 10))

        textFrame = ttk.Frame(frame)
        textFrame.pack(fill='both', expand=True)

        scrollbar = ttk.Scrollbar(textFrame)
        scrollbar.pack(side='right', fill='y')

        textWidget = tk.Text(
            textFrame,
            wrap='word',
            font=('TkFixedFont', 10),
            yscrollcommand=scrollbar.set,
            padx=8,
            pady=8
        )

        textWidget.pack(side='left', fill='both', expand=True)
        scrollbar.config(command=textWidget.yview)

        textWidget.insert('1.0', '\n'.join(info))
        textWidget.config(state='disabled')

        ttk.Button(
            frame,
            text='Close',
            command=popup.destroy
        ).pack(anchor='e', pady=(10, 0))

        popup.transient()
        popup.grab_set()

    def _showPrecursors(self, paramName=None):

        routeIdx = self.getSelectedRoute()

        self._showMoleculesInPyMOL(
            'outputRoute{}'.format(routeIdx),
            routeIdx,
            'precursors'
        )

    def _showIntermediates(self, paramName=None):

        routeIdx = self.getSelectedRoute()

        self._showMoleculesInPyMOL(
            'outputRoute{}Intermediates'.format(routeIdx),
            routeIdx,
            'intermediates'
        )

    def _showMoleculesInPyMOL(self, outputName, routeIdx, moleculeType):

        if type(routeIdx) is not int or routeIdx < 1:
            raise ValueError('Invalid route index.')

        fileTypes = {
            'precursors': 'Precursor',
            'intermediates': 'Intermediate'
        }

        if moleculeType not in fileTypes:
            raise ValueError('Unknown molecule type: {}'.format(moleculeType))

        if not hasattr(self.protocol, outputName):
            raise ValueError(
                'Output {} was not found.'.format(outputName)
            )

        outputSet = getattr(self.protocol, outputName)

        if outputSet is None or outputSet.getSize() == 0:
            raise ValueError(
                'No {} molecules were found for Route {}.'.format(
                    moleculeType, routeIdx
                )
            )

        extraDir = os.path.realpath(self.protocol._getExtraPath())

        pmlDir = self.protocol._getExtraPath('pmls')
        os.makedirs(pmlDir, exist_ok=True)

        pmlFile = os.path.join(
            pmlDir,
            'route{}_{}.pml'.format(routeIdx, moleculeType)
        )

        pmlLines = []

        for molIdx, mol in enumerate(outputSet, start=1):

            fileName = 'Route{}_{}{}.sdf'.format(
                routeIdx,
                fileTypes[moleculeType],
                molIdx
            )

            molFile = os.path.join(extraDir, fileName)

            # The filename is constructed from validated values,
            # not from the molecule object's stored file path.
            if not os.path.isfile(molFile):
                print('Warning: molecule file not found: {}'.format(fileName))
                continue

            molName = re.sub(
                r'\W',
                '_',
                str(mol.getMolName()),
                flags=re.ASCII
            ).strip('_')

            if not molName:
                molName = '{}{}'.format(moleculeType, molIdx)

            objectName = '{}_{}'.format(molName, molIdx)

            # Escape the path for the PyMOL command.
            pymolPath = molFile.replace('\\', '\\\\').replace('"', '\\"')

            pmlLines.extend([
                'load "{}", {}'.format(pymolPath, objectName),
                'hide everything, {}'.format(objectName),
                'show sticks, {}'.format(objectName)
            ])

        if not pmlLines:
            raise ValueError(
                'No valid {} SDF files were found.'.format(moleculeType)
            )

        pmlLines.extend([
            'bg_color white',
            'set stick_radius, 0.18',
            'zoom'
        ])

        with open(pmlFile, 'w') as f:
            f.write('\n'.join(pmlLines))

        self.launchPyMOL(pmlFile)

    def launchPyMOL(self, pmlFile):

        pymolBin = pwchemPlugin.getEnvPath(
            OPENBABEL_DIC,
            'bin/pymol'
        )

        if not os.path.exists(pymolBin):
            raise FileNotFoundError(
                'PyMOL executable not found: {}'.format(pymolBin)
            )

        environ = pwutils.Environ(os.environ)

        environ.set(
            'PATH',
            pwchemPlugin.getProgramHome(OPENBABEL_DIC, path='bin'),
            position=pwutils.Environ.BEGIN
        )

        subprocess.Popen(
            [pymolBin, os.path.abspath(pmlFile)],
            cwd=os.path.dirname(pmlFile),
            env=environ
        )
