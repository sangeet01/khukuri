"""AutoDock Vina wrapper"""

import logging
import os
import subprocess

from rdkit import Chem

logger = logging.getLogger('khukuri')


class DockingError(RuntimeError):
    """Raised when an external docking tool fails or is misconfigured."""


class VinaWrapper:
    """Interface to AutoDock Vina.

    Requires the ``vina`` binary and Open Babel (``obabel``) on PATH.

    Raises:
        DockingError: if the receptor file is missing, an external tool is
            not installed, or a subprocess exits non-zero. The message
            includes the tool name, return code and captured stderr.
    """

    def __init__(self, receptor_pdbqt, binding_site, box_size=(40, 40, 40), exhaustiveness=8):
        self.receptor = receptor_pdbqt
        self.center = binding_site
        self.box_size = box_size
        self.exhaustiveness = exhaustiveness

    @staticmethod
    def _run(cmd, tool_name):
        """
        Run an external tool without a shell and surface failures.

        Args:
            cmd: argv list (never a string; paths with spaces stay safe)
            tool_name: human-readable name for error messages

        Raises:
            DockingError: binary missing, or non-zero exit code (with
                captured stderr included in the message).
        """
        logger.debug("Running: %s", " ".join(cmd))
        try:
            result = subprocess.run(cmd, capture_output=True, text=True)
        except FileNotFoundError as exc:
            raise DockingError(
                f"{tool_name} not found on PATH — install it before docking "
                f"(tried to run: {cmd[0]})"
            ) from exc

        if result.returncode != 0:
            stderr = (result.stderr or "").strip()
            raise DockingError(
                f"{tool_name} failed with return code {result.returncode}: "
                f"{stderr or '(no stderr output)'}"
            )
        return result

    def dock_molecule(self, mol, output_prefix='ligand'):
        """
        Dock single molecule.

        Args:
            mol: RDKit Mol with at least one conformer
            output_prefix: base name for generated SDF/PDBQT files

        Returns:
            dict {'score': float or None, 'output_file': str}. The score is
            None only when Vina succeeded but its output could not be
            parsed (a warning is logged in that case).

        Raises:
            DockingError: receptor missing, invalid molecule, or a tool
                failure (see _run).
        """
        if not os.path.exists(self.receptor):
            raise DockingError(f"Receptor file not found: {self.receptor}")
        if mol is None or mol.GetNumConformers() == 0:
            raise DockingError(
                "Cannot dock molecule without a 3D conformer "
                f"(got: {type(mol).__name__ if mol is not None else 'None'})"
            )

        # Save as SDF
        sdf_file = f"{output_prefix}.sdf"
        writer = Chem.SDWriter(sdf_file)
        try:
            writer.write(mol)
        finally:
            writer.close()
        if not os.path.exists(sdf_file):
            raise DockingError(f"Failed to write ligand SDF: {sdf_file}")

        # Convert to PDBQT
        pdbqt_file = f"{output_prefix}.pdbqt"
        self._run(
            [
                "obabel", sdf_file,
                "-O", pdbqt_file,
                "--partialcharge", "gasteiger",
                "-h",
            ],
            "obabel",
        )
        if not os.path.exists(pdbqt_file):
            raise DockingError(
                f"obabel exited successfully but produced no PDBQT file: {pdbqt_file}"
            )

        # Run Vina
        output_file = f"{output_prefix}_out.pdbqt"
        self._run(
            [
                "vina",
                "--receptor", self.receptor,
                "--ligand", pdbqt_file,
                "--center_x", f"{self.center[0]:.2f}",
                "--center_y", f"{self.center[1]:.2f}",
                "--center_z", f"{self.center[2]:.2f}",
                "--size_x", str(self.box_size[0]),
                "--size_y", str(self.box_size[1]),
                "--size_z", str(self.box_size[2]),
                "--out", output_file,
                "--exhaustiveness", str(self.exhaustiveness),
            ],
            "vina",
        )

        if not os.path.exists(output_file):
            raise DockingError(
                f"vina exited successfully but produced no output file: {output_file}"
            )

        score = self._extract_score(output_file)
        return {'score': score, 'output_file': output_file}

    def _extract_score(self, output_file):
        """Extract Vina score; returns None (with a logged warning) if absent."""
        if not os.path.exists(output_file):
            logger.warning("Vina output file missing: %s", output_file)
            return None
        try:
            with open(output_file, 'r') as f:
                for line in f:
                    if line.startswith('REMARK VINA RESULT:'):
                        parts = line.split()
                        if len(parts) >= 4:
                            return float(parts[3])
        except (OSError, ValueError) as e:
            logger.warning("Failed to parse Vina score from %s: %s", output_file, e)
            return None
        logger.warning("No 'REMARK VINA RESULT' line found in %s", output_file)
        return None
