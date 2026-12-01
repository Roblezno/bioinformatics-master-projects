#!/usr/bin/env python3
"""
Generate a simple conformational animation from related PDB structures.

Segment 1:
- command-line interface
- reading PDB IDs and chains from arguments or a text file
- basic validation and normalization
- output directory creation

Segment 2:
- download mmCIF structure files from RCSB PDB
- cache downloaded files in data/raw_structures

Segment 3:
- parse mmCIF files with Biopython
- extract the requested chain from the first model
- keep only amino-acid residues and build a one-letter sequence

Segment 4:
- match equivalent C-alpha atoms using a sequence alignment
- superimpose every structure onto the first structure
- report RMSD values against the reference

Segment 5:
- compute a pairwise RMSD matrix between aligned conformations
- order frames by input order, RMSD to reference, or nearest-neighbor path

Segment 6:
- build animation frames from ordered conformations
- optionally add simple linear interpolation frames between conformations

Segment 7:
- write a multi-model PDB file where each MODEL is one animation frame
- write TSV summary files and a human-readable summary

Segment 8:
- write a PyMOL script to render one PNG per model/frame
- optionally run PyMOL and ffmpeg to create an MP4 animation

Segment 9:
- optionally search RCSB for chains with similar protein sequence
- use the automatically found chains as the input conformations
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import requests
from Bio import Align
from Bio.PDB import MMCIFParser
from Bio.PDB.Atom import Atom
from Bio.PDB.Chain import Chain
from Bio.PDB.Polypeptide import is_aa, protein_letters_3to1
from Bio.PDB.Residue import Residue
from Bio.PDB.Superimposer import Superimposer
from Bio.PDB.Structure import Structure

RCSB_MMCIF_URL = "https://files.rcsb.org/download/{pdb_id}.cif"
RCSB_SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"


# Data containers used across the workflow.
@dataclass(frozen=True)
class PDBChain:
    """A PDB entry plus the chain that should be used from that structure."""

    pdb_id: str
    chain_id: str
    chain_id_type: str = "auth"

    @property
    def label(self) -> str:
        return f"{self.pdb_id}:{self.chain_id}"


@dataclass(frozen=True)
class StructureFile:
    """Local mmCIF file associated with a selected PDB chain."""

    pdb_chain: PDBChain
    cif_path: Path


@dataclass(frozen=True)
class ExtractedChain:
    """Parsed protein chain and sequence information used in later steps."""

    pdb_chain: PDBChain
    cif_path: Path
    structure: Structure
    chain: Chain
    residues: list[Residue]
    sequence: str


@dataclass(frozen=True)
class AlignedChain:
    """Protein chain after structural alignment to the reference chain."""

    extracted_chain: ExtractedChain
    rmsd_to_reference: float
    matched_ca_count: int


@dataclass(frozen=True)
class AtomRecord:
    """Minimal atom metadata needed to write a later PDB frame."""

    name: str
    residue_name: str
    chain_id: str
    residue_id: int
    insertion_code: str
    element: str


@dataclass(frozen=True)
class AnimationFrame:
    """One conformation/frame represented by atom metadata and coordinates."""

    label: str
    atom_records: list[AtomRecord]
    coordinates: np.ndarray
    is_interpolated: bool = False


def parse_pdb_chain(value: str) -> PDBChain:
    """
    Parse a user-provided structure identifier in PDB:CHAIN format.

    The function normalizes the PDB ID to uppercase, keeps the chain ID as
    written by the user, validates that the PDB ID has the expected four
    alphanumeric characters, and returns the information as a PDBChain object.
    """
    cleaned = value.strip()
    if not cleaned:
        raise ValueError("empty PDB entry")

    if ":" not in cleaned:
        raise ValueError(
            f"'{value}' must use the format PDB:CHAIN, " "for example 1AKE:A"
        )

    # Split only once so chain identifiers containing additional characters are
    # not accidentally discarded.
    pdb_id, chain_id = cleaned.split(":", maxsplit=1)
    pdb_id = pdb_id.strip().upper()
    chain_id = chain_id.strip()

    if len(pdb_id) != 4 or not pdb_id.isalnum():
        raise ValueError(f"'{pdb_id}' is not a valid 4-character PDB ID")
    if not chain_id:
        raise ValueError(f"'{value}' does not include a chain after ':'")

    return PDBChain(pdb_id=pdb_id, chain_id=chain_id)


# Input parsing and automatic RCSB search.
def read_pdb_file(path: Path) -> list[str]:
    """
    Read PDB:CHAIN entries from a plain text file.

    Each non-empty, non-comment line is returned unchanged so it can be parsed
    later by parse_pdb_chain. Lines beginning with # are treated as comments,
    which makes input files easier to document.
    """
    entries: list[str] = []
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            entries.append(line)
    return entries


def collect_pdb_chains(args: argparse.Namespace) -> list[PDBChain]:
    """
    Collect and deduplicate all structure chains requested on the CLI.

    Entries may come from --query, --pdbs, and/or --pdb-file. They are parsed
    into PDBChain objects and then deduplicated by their human-readable label
    while preserving the first occurrence, which keeps the user-specified order.
    """
    raw_entries: list[str] = []

    if args.query:
        raw_entries.append(args.query)

    if args.pdbs:
        raw_entries.extend(args.pdbs)

    if args.pdb_file:
        raw_entries.extend(read_pdb_file(args.pdb_file))

    if not raw_entries:
        raise ValueError(
            "provide at least one structure with --pdbs or --pdb-file"
        )

    pdb_chains = [parse_pdb_chain(entry) for entry in raw_entries]

    seen: set[str] = set()
    unique_pdb_chains: list[PDBChain] = []
    for pdb_chain in pdb_chains:
        if pdb_chain.label in seen:
            continue
        seen.add(pdb_chain.label)
        unique_pdb_chains.append(pdb_chain)

    return unique_pdb_chains


def normalize_identity_cutoff(identity_min: float) -> float:
    """
    Normalize a sequence-identity cutoff to the fraction expected by RCSB.

    Users may pass values as fractions, such as 0.9, or percentages, such as
    90. Values outside the open/closed interval (0, 1] after normalization are
    rejected to avoid sending invalid sequence-search requests.
    """
    if identity_min > 1.0:
        identity_min = identity_min / 100.0
    if identity_min <= 0.0 or identity_min > 1.0:
        raise ValueError(
            "--identity-min must be between 0 and 1, "
            "or between 0 and 100 as a percentage"
        )
    return identity_min


def parse_rcsb_polymer_instance(identifier: str) -> PDBChain | None:
    """
    Convert an RCSB polymer-instance identifier into a PDBChain.

    RCSB sequence-search hits are returned as identifiers like 1AKE.A, where
    the part after the dot is the label asym chain ID. Invalid identifiers are
    ignored by returning None instead of raising, so one malformed hit does not
    stop the whole search.
    """
    if "." not in identifier:
        return None

    pdb_id, chain_id = identifier.split(".", maxsplit=1)
    try:
        pdb_chain = parse_pdb_chain(f"{pdb_id}:{chain_id}")
        return PDBChain(
            pdb_id=pdb_chain.pdb_id,
            chain_id=pdb_chain.chain_id,
            chain_id_type="label",
        )
    except ValueError:
        return None


def search_rcsb_by_sequence(
    sequence: str, identity_cutoff: float, max_hits: int
) -> list[PDBChain]:
    """
    Search RCSB PDB for experimentally determined chains similar to a sequence.

    The function builds the JSON payload required by the RCSB search API,
    submits a protein sequence search, and converts polymer-instance hits into
    PDBChain objects that can be downloaded and processed by the rest of the
    pipeline.
    """
    # RCSB's sequence service expects a terminal query with the raw protein
    # sequence and a fractional identity cutoff.
    query = {
        "query": {
            "type": "terminal",
            "service": "sequence",
            "parameters": {
                "evalue_cutoff": 1.0,
                "identity_cutoff": identity_cutoff,
                "sequence_type": "protein",
                "value": sequence,
            },
        },
        "return_type": "polymer_instance",
        "request_options": {
            "paginate": {"start": 0, "rows": max_hits},
            "results_content_type": ["experimental"],
        },
    }

    response = requests.post(RCSB_SEARCH_URL, json=query, timeout=60)
    response.raise_for_status()
    payload = response.json()

    pdb_chains: list[PDBChain] = []
    for result in payload.get("result_set", []):
        pdb_chain = parse_rcsb_polymer_instance(result.get("identifier", ""))
        if pdb_chain is not None:
            pdb_chains.append(pdb_chain)

    return pdb_chains


def expand_with_auto_search(
    args: argparse.Namespace, initial_chains: list[PDBChain]
) -> list[PDBChain]:
    """
    Optionally expand the input list with RCSB sequence-search hits.

    When --auto-search is enabled, the query structure is downloaded first so
    its actual chain sequence can be extracted. That sequence is then used to
    find related chains, which are combined with any manually supplied chains
    and deduplicated while preserving priority: query, search hits, manual list.
    """
    if not args.auto_search:
        return initial_chains

    if not args.query:
        raise ValueError("--auto-search requires --query PDB:CHAIN")

    identity_cutoff = normalize_identity_cutoff(args.identity_min)
    query_chain = parse_pdb_chain(args.query)
    # The search is based on the sequence extracted from the real structure,
    # not on a user-provided FASTA string.
    query_file = StructureFile(
        pdb_chain=query_chain,
        cif_path=download_mmcif(
            query_chain.pdb_id,
            args.raw_dir,
            overwrite=args.overwrite_downloads,
        ),
    )
    query_extracted = extract_chain(query_file)
    search_hits = search_rcsb_by_sequence(
        query_extracted.sequence,
        identity_cutoff=identity_cutoff,
        max_hits=args.max_hits,
    )

    combined_chains = [query_chain] + search_hits + initial_chains
    unique_chains: list[PDBChain] = []
    seen: set[str] = set()
    for pdb_chain in combined_chains:
        if pdb_chain.label in seen:
            continue
        seen.add(pdb_chain.label)
        unique_chains.append(pdb_chain)

    if len(unique_chains) < 2:
        raise ValueError(
            "automatic RCSB search found fewer than two unique chains"
        )

    return unique_chains


# Structure download and chain extraction.
def download_mmcif(
    pdb_id: str, raw_dir: Path, overwrite: bool = False
) -> Path:
    """
    Download one mmCIF structure file from RCSB PDB.

    Files are cached in raw_dir using the PDB ID as the filename. Existing files
    are reused unless overwrite is requested, which avoids repeated network
    downloads during iterative runs.
    """
    raw_dir.mkdir(parents=True, exist_ok=True)
    cif_path = raw_dir / f"{pdb_id}.cif"

    if cif_path.exists() and not overwrite:
        return cif_path

    url = RCSB_MMCIF_URL.format(pdb_id=pdb_id)
    response = requests.get(url, timeout=30)

    if response.status_code == 404:
        raise ValueError(f"PDB ID {pdb_id} was not found in RCSB PDB")
    response.raise_for_status()

    cif_path.write_text(response.text, encoding="utf-8")
    return cif_path


def download_structures(
    pdb_chains: list[PDBChain], raw_dir: Path, overwrite: bool = False
) -> list[StructureFile]:
    """
    Download or reuse all selected structure files.

    Each PDBChain is paired with the local mmCIF path in a StructureFile object,
    keeping the requested chain metadata attached to the downloaded structure.
    """
    structure_files: list[StructureFile] = []

    for pdb_chain in pdb_chains:
        cif_path = download_mmcif(
            pdb_chain.pdb_id, raw_dir, overwrite=overwrite
        )
        structure_files.append(
            StructureFile(pdb_chain=pdb_chain, cif_path=cif_path)
        )

    return structure_files


def residue_to_one_letter(residue: Residue) -> str:
    """
    Convert a Biopython residue name into a one-letter amino-acid code.

    Standard and known modified amino-acid names are translated with
    Biopython's residue table. Unknown residue names are represented as X so the
    sequence alignment can still proceed.
    """
    residue_name = residue.get_resname().upper()
    return protein_letters_3to1.get(residue_name, "X")


def extract_chain(structure_file: StructureFile) -> ExtractedChain:
    """
    Parse one mmCIF file and extract the requested protein chain.

    The first model is used because these structures are treated as single
    conformations. The function supports both author chain IDs and label chain
    IDs, keeps only amino-acid residues, and builds the sequence used later for
    residue matching and structural alignment.
    """
    chain_id = structure_file.pdb_chain.chain_id
    # RCSB search results use label chain IDs, while user-provided entries are
    # normally author chain IDs. Try the most likely parser mode first.
    parser_modes = (
        (False, True)
        if structure_file.pdb_chain.chain_id_type == "label"
        else (True, False)
    )

    structure = None
    model = None
    available_chains: list[str] = []

    for use_auth_chains in parser_modes:
        parser = MMCIFParser(QUIET=True, auth_chains=use_auth_chains)
        candidate_structure = parser.get_structure(
            structure_file.pdb_chain.pdb_id, str(structure_file.cif_path)
        )
        candidate_model = candidate_structure[0]
        available_chains = [chain.id for chain in candidate_model]
        structure = candidate_structure
        model = candidate_model
        if chain_id in candidate_model:
            break

    if model is None or chain_id not in model:
        available = ", ".join(available_chains)
        raise ValueError(
            f"chain {chain_id} was not found in "
            f"{structure_file.pdb_chain.pdb_id}. "
            f"Available chains: {available}"
        )

    chain = model[chain_id]
    # Keep modified amino acids as protein residues; they are converted to X if
    # no one-letter mapping is available.
    residues = [residue for residue in chain if is_aa(residue, standard=False)]

    if not residues:
        raise ValueError(
            f"chain {structure_file.pdb_chain.label} has no amino-acid residues"
        )

    sequence = "".join(residue_to_one_letter(residue) for residue in residues)

    return ExtractedChain(
        pdb_chain=structure_file.pdb_chain,
        cif_path=structure_file.cif_path,
        structure=structure,
        chain=chain,
        residues=residues,
        sequence=sequence,
    )


def extract_chains(
    structure_files: list[StructureFile],
) -> list[ExtractedChain]:
    """
    Extract the requested chain from every downloaded structure file.

    This is a small batch wrapper around extract_chain that keeps the pipeline
    stages readable in main().
    """
    return [
        extract_chain(structure_file) for structure_file in structure_files
    ]


# Structural alignment and RMSD calculations.
def residue_ca_atom(residue: Residue) -> Atom | None:
    """
    Return the C-alpha atom from a residue if it exists.

    C-alpha atoms provide a compact representation of the protein backbone and
    are used here for sequence-aligned structural superposition and RMSD
    calculations. Missing C-alpha atoms are skipped by returning None.
    """
    if "CA" not in residue:
        return None
    return residue["CA"]


def matched_ca_atoms(
    reference: ExtractedChain, mobile: ExtractedChain
) -> tuple[list[Atom], list[Atom]]:
    """
    Find paired C-alpha atoms between two chains using sequence alignment.

    A global sequence alignment identifies residue positions that correspond
    between the reference and mobile chains. For each aligned residue pair, the
    function collects both C-alpha atoms when present, producing parallel atom
    lists suitable for Biopython's Superimposer.
    """
    # Sequence alignment lets the code compare related proteins even when they
    # have insertions, deletions, or different residue numbering schemes.
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    alignment = aligner.align(reference.sequence, mobile.sequence)[0]

    reference_atoms: list[Atom] = []
    mobile_atoms: list[Atom] = []

    for reference_block, mobile_block in zip(
        alignment.aligned[0], alignment.aligned[1]
    ):
        reference_start, reference_end = reference_block
        mobile_start, mobile_end = mobile_block
        block_length = min(
            reference_end - reference_start, mobile_end - mobile_start
        )

        for offset in range(block_length):
            reference_residue = reference.residues[reference_start + offset]
            mobile_residue = mobile.residues[mobile_start + offset]
            reference_ca = residue_ca_atom(reference_residue)
            mobile_ca = residue_ca_atom(mobile_residue)

            if reference_ca is None or mobile_ca is None:
                continue

            reference_atoms.append(reference_ca)
            mobile_atoms.append(mobile_ca)

    return reference_atoms, mobile_atoms


def align_to_reference(
    extracted_chains: list[ExtractedChain], min_ca_atoms: int = 10
) -> list[AlignedChain]:
    """
    Superimpose every chain onto the first chain and calculate reference RMSDs.

    The first extracted chain is the structural reference. Each subsequent chain
    is aligned through matched C-alpha atoms, transformed in place, and stored
    with its RMSD and the number of atoms used for the fit.
    """
    if not extracted_chains:
        raise ValueError("no chains available for structural alignment")

    reference = extracted_chains[0]
    aligned_chains = [
        AlignedChain(
            extracted_chain=reference,
            rmsd_to_reference=0.0,
            matched_ca_count=sum(
                1 for residue in reference.residues if residue_ca_atom(residue)
            ),
        )
    ]

    for mobile in extracted_chains[1:]:
        reference_atoms, mobile_atoms = matched_ca_atoms(reference, mobile)

        if len(reference_atoms) < min_ca_atoms:
            raise ValueError(
                f"only {len(reference_atoms)} equivalent C-alpha "
                "atoms were found between "
                f"{reference.pdb_chain.label} and "
                f"{mobile.pdb_chain.label}"
            )

        # The transformation is applied to all atoms in the mobile structure so
        # later output frames are already in the reference coordinate system.
        superimposer = Superimposer()
        superimposer.set_atoms(reference_atoms, mobile_atoms)
        superimposer.apply(mobile.structure.get_atoms())

        aligned_chains.append(
            AlignedChain(
                extracted_chain=mobile,
                rmsd_to_reference=float(superimposer.rms),
                matched_ca_count=len(reference_atoms),
            )
        )

    return aligned_chains


def ca_coordinate_array(
    chain_a: ExtractedChain, chain_b: ExtractedChain
) -> tuple[np.ndarray, np.ndarray]:
    """
    Return coordinate arrays for paired C-alpha atoms from two chains.

    The returned arrays have matching order and shape, allowing direct RMSD
    calculation without additional residue bookkeeping.
    """
    atoms_a, atoms_b = matched_ca_atoms(chain_a, chain_b)
    if not atoms_a:
        raise ValueError(
            "no equivalent C-alpha atoms found between "
            f"{chain_a.pdb_chain.label} and "
            f"{chain_b.pdb_chain.label}"
        )

    coords_a = np.array([atom.coord for atom in atoms_a], dtype=float)
    coords_b = np.array([atom.coord for atom in atoms_b], dtype=float)
    return coords_a, coords_b


def rmsd_from_coordinates(coords_a: np.ndarray, coords_b: np.ndarray) -> float:
    """
    Calculate root-mean-square deviation between two coordinate arrays.

    coords_a and coords_b must contain corresponding atoms in the same order.
    The result is reported in the same distance units as the input coordinates,
    which for PDB/mmCIF structures is Angstroms.
    """
    differences = coords_a - coords_b
    squared_distances = np.sum(differences * differences, axis=1)
    return float(np.sqrt(np.mean(squared_distances)))


def pairwise_rmsd_matrix(aligned_chains: list[AlignedChain]) -> np.ndarray:
    """
    Compute a symmetric pairwise RMSD matrix for all aligned conformations.

    Each off-diagonal entry compares two already-superimposed chains using their
    sequence-matched C-alpha atoms. The diagonal remains zero because each
    conformation is identical to itself.
    """
    chain_count = len(aligned_chains)
    matrix = np.zeros((chain_count, chain_count), dtype=float)

    for i in range(chain_count):
        for j in range(i + 1, chain_count):
            chain_i = aligned_chains[i].extracted_chain
            chain_j = aligned_chains[j].extracted_chain
            coords_i, coords_j = ca_coordinate_array(chain_i, chain_j)
            rmsd = rmsd_from_coordinates(coords_i, coords_j)
            matrix[i, j] = rmsd
            matrix[j, i] = rmsd

    return matrix


def nearest_neighbor_order(rmsd_matrix: np.ndarray) -> list[int]:
    """
    Build a greedy nearest-neighbor order through conformational space.

    Starting from the first structure, the next frame is always the unused
    conformation with the smallest RMSD from the current one. This is a simple
    heuristic for making transitions between frames look less abrupt.
    """
    if rmsd_matrix.shape[0] == 0:
        return []

    order = [0]
    unused = set(range(1, rmsd_matrix.shape[0]))

    while unused:
        current = order[-1]
        next_index = min(
            unused, key=lambda candidate: rmsd_matrix[current, candidate]
        )
        order.append(next_index)
        unused.remove(next_index)

    return order


def order_aligned_chains(
    aligned_chains: list[AlignedChain], order_method: str
) -> tuple[list[AlignedChain], np.ndarray, list[int]]:
    """
    Order aligned chains according to the selected frame-ordering strategy.

    The function always computes the pairwise RMSD matrix for reporting. It then
    returns the ordered chain list, the full matrix in original input order, and
    the index mapping used to reconstruct where each ordered frame came from.
    """
    rmsd_matrix = pairwise_rmsd_matrix(aligned_chains)

    if order_method == "input":
        order = list(range(len(aligned_chains)))
    elif order_method == "rmsd":
        order = sorted(
            range(len(aligned_chains)),
            key=lambda index: aligned_chains[index].rmsd_to_reference,
        )
    elif order_method == "nearest":
        order = nearest_neighbor_order(rmsd_matrix)
    else:
        raise ValueError(f"unknown order method: {order_method}")

    ordered_chains = [aligned_chains[index] for index in order]
    return ordered_chains, rmsd_matrix, order


# Frame construction and simple coordinate interpolation.
def atom_key(residue: Residue, atom: Atom) -> tuple[int, str, str, str]:
    """
    Build a stable atom identifier from residue and atom metadata.

    The key combines residue number, insertion code, residue name, and atom name.
    It is used when matching atoms by exact residue identity across structures
    that already share residue numbering.
    """
    residue_number = residue.id[1]
    insertion_code = residue.id[2].strip()
    atom_name = atom.get_name().strip()
    residue_name = residue.get_resname().upper()
    return residue_number, insertion_code, residue_name, atom_name


def atom_record_from_atom(
    chain_id: str, residue: Residue, atom: Atom
) -> AtomRecord:
    """
    Convert a Biopython atom into the metadata needed for PDB output.

    Coordinates are stored separately in AnimationFrame objects, so this record
    keeps only the identifiers and formatting fields required to reconstruct an
    ATOM line later.
    """
    element = (atom.element or atom.get_name()[0]).strip().upper()
    return AtomRecord(
        name=atom.get_name().strip(),
        residue_name=residue.get_resname().upper(),
        chain_id=chain_id,
        residue_id=residue.id[1],
        insertion_code=residue.id[2].strip(),
        element=element,
    )


def chain_atom_coordinates(
    extracted_chain: ExtractedChain,
) -> dict[tuple[int, str, str, str], tuple[AtomRecord, np.ndarray]]:
    """
    Collect atom metadata and coordinates from one extracted chain.

    The returned dictionary allows quick lookup of an atom by its stable key,
    which is useful when building frames from atoms shared across multiple
    conformations.
    """
    atoms: dict[tuple[int, str, str, str], tuple[AtomRecord, np.ndarray]] = {}

    for residue in extracted_chain.residues:
        for atom in residue:
            key = atom_key(residue, atom)
            record = atom_record_from_atom(
                extracted_chain.pdb_chain.chain_id, residue, atom
            )
            atoms[key] = (record, np.array(atom.coord, dtype=float))

    return atoms


def common_atom_frame(
    aligned_chain: AlignedChain, common_keys: list[tuple[int, str, str, str]]
) -> AnimationFrame:
    """
    Build one animation frame from exact atom keys shared by all conformations.

    This helper keeps atom order consistent with common_keys, ensuring every
    frame contains the same atoms in the same order before interpolation or PDB
    writing.
    """
    atom_map = chain_atom_coordinates(aligned_chain.extracted_chain)
    atom_records = [atom_map[key][0] for key in common_keys]
    coordinates = np.array(
        [atom_map[key][1] for key in common_keys], dtype=float
    )

    return AnimationFrame(
        label=aligned_chain.extracted_chain.pdb_chain.label,
        atom_records=atom_records,
        coordinates=coordinates,
        is_interpolated=False,
    )


def common_atom_keys(
    ordered_chains: list[AlignedChain],
) -> list[tuple[int, str, str, str]]:
    """
    Find exact atom keys that are present in every ordered conformation.

    The order follows the first conformation so downstream frames remain stable
    and predictable. This function is retained for exact-numbering workflows,
    although the current animation builder uses sequence-aligned atom matching.
    """
    if not ordered_chains:
        return []

    first_keys = list(
        chain_atom_coordinates(ordered_chains[0].extracted_chain).keys()
    )
    shared_keys = set(first_keys)

    for aligned_chain in ordered_chains[1:]:
        shared_keys &= set(
            chain_atom_coordinates(aligned_chain.extracted_chain).keys()
        )

    return [key for key in first_keys if key in shared_keys]


def aligned_residue_map(
    reference: ExtractedChain, mobile: ExtractedChain
) -> dict[int, Residue]:
    """
    Map reference residue indices to the corresponding residues in another chain.

    A global sequence alignment is used so residues can be matched even when the
    structures have different numbering, insertions, or deletions. The returned
    map is indexed by the reference chain's residue list positions.
    """
    if reference is mobile:
        return {
            residue_index: residue
            for residue_index, residue in enumerate(reference.residues)
        }

    # Reuse sequence alignment here because atom-level interpolation requires a
    # consistent residue correspondence across all conformations.
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    alignment = aligner.align(reference.sequence, mobile.sequence)[0]

    residue_map: dict[int, Residue] = {}
    for reference_block, mobile_block in zip(
        alignment.aligned[0], alignment.aligned[1]
    ):
        reference_start, reference_end = reference_block
        mobile_start, mobile_end = mobile_block
        block_length = min(
            reference_end - reference_start, mobile_end - mobile_start
        )

        for offset in range(block_length):
            reference_index = reference_start + offset
            mobile_index = mobile_start + offset
            residue_map[reference_index] = mobile.residues[mobile_index]

    return residue_map


def residue_atom_names(residue: Residue) -> list[str]:
    """
    Return atom names from one residue in the order stored by Biopython.

    Preserving file order gives deterministic atom ordering in output frames and
    avoids visual jitter caused by inconsistent atom ordering between models.
    """
    return [atom.get_name().strip() for atom in residue]


def common_aligned_atom_specs(
    ordered_chains: list[AlignedChain],
) -> tuple[list[tuple[int, str]], list[dict[int, Residue]]]:
    """
    Find atom positions that can be compared across all ordered conformations.

    The reference chain defines residue order. For each reference residue that
    exists in every aligned chain, the function keeps atom names shared by all
    corresponding residues and returns compact specifications of those atoms.
    """
    if not ordered_chains:
        return [], []

    reference = ordered_chains[0].extracted_chain
    residue_maps = [
        aligned_residue_map(reference, aligned_chain.extracted_chain)
        for aligned_chain in ordered_chains
    ]
    specs: list[tuple[int, str]] = []

    # Only residues and atom names present in every conformation are safe to use
    # for interpolation, because every frame must have the same atom count.
    for reference_index, reference_residue in enumerate(reference.residues):
        if any(reference_index not in residue_map for residue_map in residue_maps):
            continue

        shared_atom_names = set(residue_atom_names(reference_residue))
        for residue_map in residue_maps[1:]:
            shared_atom_names &= set(
                residue_atom_names(residue_map[reference_index])
            )

        for atom_name in residue_atom_names(reference_residue):
            if atom_name in shared_atom_names:
                specs.append((reference_index, atom_name))

    return specs, residue_maps


def common_aligned_atom_frame(
    aligned_chain: AlignedChain,
    residue_map: dict[int, Residue],
    atom_specs: list[tuple[int, str]],
) -> AnimationFrame:
    """
    Build one animation frame from sequence-aligned shared atom positions.

    atom_specs defines the reference residue index and atom name for each output
    atom. The residue_map translates those reference positions into residues in
    the current conformation, keeping frame contents consistent across chains.
    """
    atom_records: list[AtomRecord] = []
    coordinates: list[np.ndarray] = []
    chain_id = aligned_chain.extracted_chain.pdb_chain.chain_id

    for reference_index, atom_name in atom_specs:
        residue = residue_map[reference_index]
        atom = residue[atom_name]
        atom_records.append(atom_record_from_atom(chain_id, residue, atom))
        coordinates.append(np.array(atom.coord, dtype=float))

    return AnimationFrame(
        label=aligned_chain.extracted_chain.pdb_chain.label,
        atom_records=atom_records,
        coordinates=np.array(coordinates, dtype=float),
        is_interpolated=False,
    )


def interpolate_frames(
    start_frame: AnimationFrame, end_frame: AnimationFrame, steps: int
) -> list[AnimationFrame]:
    """
    Create linearly interpolated coordinate frames between two conformations.

    Interpolation does not perform molecular dynamics or energy minimization; it
    simply blends corresponding atom coordinates to create smoother visual
    transitions in the rendered movie.
    """
    interpolated_frames: list[AnimationFrame] = []

    for step in range(1, steps + 1):
        # Fractions are evenly spaced between the endpoints, excluding the real
        # start and end frames because those are already present in the sequence.
        fraction = step / (steps + 1)
        coordinates = (
            1.0 - fraction
        ) * start_frame.coordinates + fraction * end_frame.coordinates
        interpolated_frames.append(
            AnimationFrame(
                label=(
                    f"interp_{start_frame.label}_to_"
                    f"{end_frame.label}_{step:02d}"
                ),
                atom_records=start_frame.atom_records,
                coordinates=coordinates,
                is_interpolated=True,
            )
        )

    return interpolated_frames


def build_animation_frames(
    ordered_chains: list[AlignedChain],
    interpolate: bool,
    rmsd_threshold: float,
    interpolation_steps: int,
) -> list[AnimationFrame]:
    """
    Build the final frame list used for PDB output and optional rendering.

    First, every real conformation is converted into a frame with the same
    sequence-aligned atoms in the same order. If interpolation is enabled,
    additional synthetic frames are inserted between neighboring conformations
    whose all-atom RMSD exceeds the selected threshold.
    """
    atom_specs, residue_maps = common_aligned_atom_specs(ordered_chains)
    if not atom_specs:
        raise ValueError(
            "no sequence-aligned common atoms were found across the "
            "ordered conformations"
        )

    # Base frames represent experimentally determined structures after
    # superposition; interpolated frames are added only after this step.
    base_frames = [
        common_aligned_atom_frame(aligned_chain, residue_map, atom_specs)
        for aligned_chain, residue_map in zip(ordered_chains, residue_maps)
    ]

    if not interpolate or len(base_frames) < 2:
        return base_frames

    final_frames: list[AnimationFrame] = []

    for start_frame, end_frame in zip(base_frames, base_frames[1:]):
        final_frames.append(start_frame)
        step_rmsd = rmsd_from_coordinates(
            start_frame.coordinates, end_frame.coordinates
        )
        if step_rmsd > rmsd_threshold:
            final_frames.extend(
                interpolate_frames(start_frame, end_frame, interpolation_steps)
            )

    final_frames.append(base_frames[-1])
    return final_frames


# PDB, TSV, and summary output writers.
def format_pdb_atom_line(
    serial: int, atom_record: AtomRecord, coordinate: np.ndarray
) -> str:
    """
    Format one atom as a fixed-width PDB ATOM line.

    PDB files use column-sensitive formatting, so residue names, atom names,
    coordinates, occupancy, B-factor, and element fields are placed at specific
    widths to remain readable by PyMOL and other molecular viewers.
    """
    insertion_code = (
        atom_record.insertion_code[:1] if atom_record.insertion_code else " "
    )
    atom_name = atom_record.name[:4]
    residue_name = atom_record.residue_name[:3]
    chain_id = atom_record.chain_id[:1]
    element = atom_record.element[:2].rjust(2)
    x, y, z = coordinate

    return (
        f"ATOM  {serial:5d} {atom_name:^4s} {residue_name:>3s} {chain_id:1s}"
        f"{atom_record.residue_id:4d}{insertion_code:1s}   "
        f"{x:8.3f}{y:8.3f}{z:8.3f}"
        f"  1.00  0.00          {element:>2s}\n"
    )


def write_multimodel_pdb(
    animation_frames: list[AnimationFrame], output_path: Path
) -> None:
    """
    Write all animation frames into a multi-model PDB file.

    Each MODEL block represents one frame/state. PyMOL can load this file as a
    multi-state object, making it straightforward to render each model as a
    separate image for the final animation.
    """
    with output_path.open("w", encoding="utf-8") as handle:
        handle.write("REMARK Generated by tarea3_protein_animation.py\n")
        handle.write("REMARK Each MODEL is one animation frame/conformation\n")

        # MODEL/ENDMDL delimiters tell molecular viewers that each block is a
        # separate state of the same animated object.
        for model_index, frame in enumerate(animation_frames, start=1):
            handle.write(f"MODEL     {model_index:4d}\n")
            handle.write(f"REMARK Frame label: {frame.label}\n")
            handle.write(f"REMARK Interpolated: {frame.is_interpolated}\n")

            for atom_index, (atom_record, coordinate) in enumerate(
                zip(frame.atom_records, frame.coordinates), start=1
            ):
                handle.write(
                    format_pdb_atom_line(atom_index, atom_record, coordinate)
                )

            handle.write("TER\n")
            handle.write("ENDMDL\n")

        handle.write("END\n")


def write_selected_structures(
    path: Path,
    structure_files: list[StructureFile],
    extracted_chains: list[ExtractedChain],
) -> None:
    """
    Write a TSV table describing the structures used in the run.

    The table records the original PDB IDs, chain IDs, local mmCIF paths,
    residue counts, and extracted sequences so the user can audit exactly which
    chains contributed to the animation.
    """
    with path.open("w", encoding="utf-8") as handle:
        header = [
            "index",
            "pdb_id",
            "chain_id",
            "label",
            "cif_path",
            "residue_count",
            "sequence",
        ]
        handle.write("\t".join(header) + "\n")
        for index, (structure_file, extracted_chain) in enumerate(
            zip(structure_files, extracted_chains), start=1
        ):
            handle.write(
                f"{index}\t"
                f"{structure_file.pdb_chain.pdb_id}\t"
                f"{structure_file.pdb_chain.chain_id}\t"
                f"{structure_file.pdb_chain.label}\t"
                f"{structure_file.cif_path}\t"
                f"{len(extracted_chain.residues)}\t"
                f"{extracted_chain.sequence}\n"
            )


def write_rmsd_matrix(
    path: Path, aligned_chains: list[AlignedChain], rmsd_matrix: np.ndarray
) -> None:
    """
    Write the pairwise RMSD matrix to a tab-separated text file.

    Rows and columns are labeled with PDB:CHAIN identifiers, making the matrix
    easy to inspect manually or import into spreadsheet/statistics software.
    """
    labels = [
        aligned_chain.extracted_chain.pdb_chain.label
        for aligned_chain in aligned_chains
    ]

    with path.open("w", encoding="utf-8") as handle:
        handle.write("label\t" + "\t".join(labels) + "\n")
        for label, row in zip(labels, rmsd_matrix):
            values = "\t".join(f"{value:.6f}" for value in row)
            handle.write(f"{label}\t{values}\n")


def write_frame_order(
    path: Path, ordered_chains: list[AlignedChain], frame_order: list[int]
) -> None:
    """
    Write the order of original conformations used as animation keyframes.

    The output links final frame numbers back to original input indices and
    includes RMSD-to-reference values and matched C-alpha counts for context.
    """
    with path.open("w", encoding="utf-8") as handle:
        handle.write(
            "frame\tinput_index\tlabel\trmsd_to_reference\tmatched_ca_count\n"
        )
        for frame_number, aligned_chain in enumerate(ordered_chains, start=1):
            handle.write(
                f"{frame_number}\t"
                f"{frame_order[frame_number - 1] + 1}\t"
                f"{aligned_chain.extracted_chain.pdb_chain.label}\t"
                f"{aligned_chain.rmsd_to_reference:.6f}\t"
                f"{aligned_chain.matched_ca_count}\n"
            )


def write_animation_frames_table(
    path: Path, animation_frames: list[AnimationFrame]
) -> None:
    """
    Write a TSV table with one row per final animation frame.

    This includes both experimental conformations and synthetic interpolated
    frames, along with the atom count used in each frame.
    """
    with path.open("w", encoding="utf-8") as handle:
        handle.write("frame\tlabel\tis_interpolated\tatom_count\n")
        for frame_number, frame in enumerate(animation_frames, start=1):
            handle.write(
                f"{frame_number}\t"
                f"{frame.label}\t"
                f"{frame.is_interpolated}\t"
                f"{len(frame.atom_records)}\n"
            )


def write_summary(
    path: Path,
    args: argparse.Namespace,
    pdb_chains: list[PDBChain],
    aligned_chains: list[AlignedChain],
    ordered_chains: list[AlignedChain],
    animation_frames: list[AnimationFrame],
) -> None:
    """
    Write a human-readable summary of the complete animation run.

    The summary captures key settings, input structures, alignment reference,
    frame counts, interpolation counts, and the final ordered conformations so
    the run can be understood without opening all TSV outputs.
    """
    interpolated_count = sum(
        1 for frame in animation_frames if frame.is_interpolated
    )
    reference_label = (
        aligned_chains[0].extracted_chain.pdb_chain.label
        if aligned_chains
        else "NA"
    )

    with path.open("w", encoding="utf-8") as handle:
        handle.write("Tarea 3 - Bioinformatica estructural\n")
        handle.write("Protein conformational animation summary\n\n")
        handle.write(
            "Input structures: "
            f"{', '.join(pdb_chain.label for pdb_chain in pdb_chains)}\n"
        )
        handle.write(f"Reference for alignment: {reference_label}\n")
        handle.write(f"Order method: {args.order}\n")
        handle.write(f"Automatic RCSB search enabled: {args.auto_search}\n")
        if args.auto_search:
            handle.write(f"RCSB query: {args.query}\n")
            handle.write(f"RCSB max hits: {args.max_hits}\n")
        handle.write(f"RCSB identity minimum: {args.identity_min}\n")
        handle.write(f"Interpolation enabled: {args.interpolate}\n")
        handle.write(f"PyMOL representation: {args.representation}\n")
        handle.write(f"RMSD threshold: {args.rmsd_threshold:.3f} A\n")
        handle.write(f"Interpolation steps: {args.interpolation_steps}\n")
        handle.write(f"Original conformations: {len(ordered_chains)}\n")
        handle.write(f"Final animation frames: {len(animation_frames)}\n")
        handle.write(f"Interpolated frames: {interpolated_count}\n")
        if animation_frames:
            handle.write(
                f"Atoms per frame: {len(animation_frames[0].atom_records)}\n"
            )
        handle.write("\nOrdered conformations:\n")
        for index, aligned_chain in enumerate(ordered_chains, start=1):
            handle.write(
                f"  {index}. {aligned_chain.extracted_chain.pdb_chain.label}\n"
            )


# PyMOL and ffmpeg rendering helpers.
def write_pymol_script(
    path: Path,
    multimodel_pdb: Path,
    frames_dir: Path,
    frame_count: int,
    width: int,
    height: int,
    representation: str,
) -> None:
    """
    Write a PyMOL script that renders one PNG image per PDB model/state.

    The script loads the multi-model PDB, applies the selected molecular
    representation, orients the protein, and loops through states to create
    numbered PNG files that ffmpeg can later combine into an MP4.
    """
    frames_dir_for_pymol = frames_dir.resolve()
    pdb_for_pymol = multimodel_pdb.resolve()

    with path.open("w", encoding="utf-8") as handle:
        handle.write("reinitialize\n")
        handle.write(f"load {pdb_for_pymol}, protein_movie\n")
        handle.write("hide everything\n")
        # Representation-specific commands control the visual style used in the
        # rendered frames, while the later settings improve image quality.
        if representation == "cartoon":
            handle.write("show cartoon, protein_movie\n")
            handle.write("color slate, protein_movie\n")
        elif representation == "spheres":
            handle.write("show spheres, protein_movie\n")
            handle.write("color atomic, protein_movie\n")
            handle.write("set sphere_scale, 0.25\n")
        elif representation == "sticks":
            handle.write("show sticks, protein_movie\n")
            handle.write("color atomic, protein_movie\n")
            handle.write("set stick_radius, 0.15\n")
        else:
            raise ValueError(f"unknown PyMOL representation: {representation}")
        handle.write("bg_color white\n")
        handle.write("set ray_opaque_background, off\n")
        handle.write("set antialias, 2\n")
        handle.write("set cartoon_fancy_helices, 1\n")
        handle.write("orient protein_movie\n")
        handle.write("zoom protein_movie, 8\n")
        # Embedded Python gives PyMOL a compact loop for rendering every state
        # with a predictable frame_0001.png naming scheme.
        handle.write(f"python\n")
        handle.write("import os\n")
        handle.write(f"frames_dir = r'{frames_dir_for_pymol}'\n")
        handle.write("os.makedirs(frames_dir, exist_ok=True)\n")
        handle.write(f"for state in range(1, {frame_count + 1}):\n")
        handle.write("    cmd.frame(state)\n")
        handle.write("    cmd.set('state', state, 'protein_movie')\n")
        handle.write(
            "    cmd.png(\n"
            "        os.path.join(frames_dir, "
            "f'frame_{state:04d}.png'),\n"
            f"        width={width},\n"
            f"        height={height},\n"
            "        ray=1,\n"
            "    )\n"
        )
        handle.write("python end\n")
        handle.write("quit\n")


def run_external_command(command: list[str]) -> None:
    """
    Run an external command and translate failures into readable errors.

    Missing executables and non-zero exit codes are converted to RuntimeError so
    main() can report them through argparse's user-friendly error handling.
    """
    try:
        subprocess.run(command, check=True)
    except FileNotFoundError as error:
        raise RuntimeError(
            f"required executable was not found: {command[0]}"
        ) from error
    except subprocess.CalledProcessError as error:
        raise RuntimeError(
            "command failed with exit code "
            f"{error.returncode}: {' '.join(command)}"
        ) from error


def render_animation(
    pymol_script: Path,
    frames_dir: Path,
    mp4_path: Path,
    fps: int,
    pymol_command: str,
) -> None:
    """
    Render PNG frames with PyMOL and combine them into an MP4 with ffmpeg.

    Existing PNG frames are removed first to prevent stale images from previous
    runs being included. PyMOL creates one image per PDB model, then ffmpeg
    encodes those numbered images into a broadly compatible H.264-style MP4.
    """
    frames_dir.mkdir(parents=True, exist_ok=True)
    # Remove stale frames so ffmpeg only sees images generated by this run.
    for old_frame in frames_dir.glob("frame_*.png"):
        old_frame.unlink()

    run_external_command([pymol_command, "-cq", str(pymol_script)])

    frame_pattern = frames_dir / "frame_%04d.png"
    run_external_command(
        [
            "ffmpeg",
            "-y",
            "-framerate",
            str(fps),
            "-i",
            str(frame_pattern),
            "-vf",
            "scale=trunc(iw/2)*2:trunc(ih/2)*2",
            "-pix_fmt",
            "yuv420p",
            str(mp4_path),
        ]
    )


def write_outputs(
    output_dir: Path,
    args: argparse.Namespace,
    pdb_chains: list[PDBChain],
    structure_files: list[StructureFile],
    extracted_chains: list[ExtractedChain],
    aligned_chains: list[AlignedChain],
    ordered_chains: list[AlignedChain],
    rmsd_matrix: np.ndarray,
    frame_order: list[int],
    animation_frames: list[AnimationFrame],
) -> dict[str, Path]:
    """
    Write every non-rendered output file produced by the pipeline.

    This centralizes output path creation and calls all individual writer
    helpers. The returned dictionary is reused by rendering and by the final
    console report.
    """
    output_dir.mkdir(parents=True, exist_ok=True)

    # Keep all output names in one dictionary so downstream code can report and
    # reuse paths without duplicating filename strings.
    output_paths = {
        "multimodel_pdb": output_dir / "animation_models.pdb",
        "pymol_script": output_dir / "movie.pml",
        "frames_dir": output_dir / "frames",
        "mp4": output_dir / "animation.mp4",
        "selected_structures": output_dir / "selected_structures.tsv",
        "rmsd_matrix": output_dir / "rmsd_matrix.tsv",
        "frame_order": output_dir / "frame_order.tsv",
        "frames": output_dir / "frames.tsv",
        "summary": output_dir / "summary.txt",
    }

    write_multimodel_pdb(animation_frames, output_paths["multimodel_pdb"])
    write_pymol_script(
        output_paths["pymol_script"],
        output_paths["multimodel_pdb"],
        output_paths["frames_dir"],
        len(animation_frames),
        args.width,
        args.height,
        args.representation,
    )
    write_selected_structures(
        output_paths["selected_structures"], structure_files, extracted_chains
    )
    write_rmsd_matrix(output_paths["rmsd_matrix"], aligned_chains, rmsd_matrix)
    write_frame_order(output_paths["frame_order"], ordered_chains, frame_order)
    write_animation_frames_table(output_paths["frames"], animation_frames)
    write_summary(
        output_paths["summary"],
        args,
        pdb_chains,
        aligned_chains,
        ordered_chains,
        animation_frames,
    )

    return output_paths


# Command-line interface definition.
def build_arg_parser() -> argparse.ArgumentParser:
    """
    Create and configure the command-line argument parser.

    All user-facing options are defined here, including input selection,
    automatic RCSB search settings, alignment thresholds, frame-ordering and
    interpolation controls, rendering options, and output locations.
    """
    parser = argparse.ArgumentParser(
        description=(
            "Create a simple protein conformational animation from related "
            "PDB structures. Input structures must be given as PDB:CHAIN."
        )
    )
    parser.add_argument(
        "--query",
        help=(
            "Reference/query structure in PDB:CHAIN format. "
            "Required with --auto-search."
        ),
    )
    parser.add_argument(
        "--auto-search",
        action="store_true",
        help=(
            "Search RCSB automatically for chains with similar "
            "protein sequence to --query."
        ),
    )
    parser.add_argument(
        "--max-hits",
        type=int,
        default=10,
        help=(
            "Maximum number of RCSB sequence-search hits used "
            "with --auto-search. Default: 10"
        ),
    )
    parser.add_argument(
        "--identity-min",
        type=float,
        default=90.0,
        help=(
            "Minimum sequence identity for --auto-search. "
            "Accepts 90 or 0.90. Default: 90"
        ),
    )
    parser.add_argument(
        "--pdbs",
        nargs="+",
        help=(
            "List of structures in PDB:CHAIN format, "
            "for example 1AKE:A 4AKE:A."
        ),
    )
    parser.add_argument(
        "--pdb-file",
        type=Path,
        help=(
            "Text file with one PDB:CHAIN entry per line. "
            "Blank lines and # comments are ignored."
        ),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("output"),
        help="Output directory. Default: output",
    )
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=Path("data/raw_structures"),
        help=(
            "Directory for downloaded mmCIF files. "
            "Default: data/raw_structures"
        ),
    )
    parser.add_argument(
        "--overwrite-downloads",
        action="store_true",
        help="Download mmCIF files again even if they already exist locally.",
    )
    parser.add_argument(
        "--min-ca-atoms",
        type=int,
        default=10,
        help=(
            "Minimum number of equivalent C-alpha atoms required "
            "for alignment. Default: 10"
        ),
    )
    parser.add_argument(
        "--order",
        choices=["input", "rmsd", "nearest"],
        default="input",
        help=(
            "Frame order: keep input order, sort by RMSD to "
            "reference, or use nearest neighbor. Default: input"
        ),
    )
    parser.add_argument(
        "--interpolate",
        action="store_true",
        help=(
            "Add simple linear interpolation frames between "
            "distant conformations."
        ),
    )
    parser.add_argument(
        "--rmsd-threshold",
        type=float,
        default=3.0,
        help=(
            "RMSD threshold in Angstroms for adding interpolation "
            "frames. Default: 3.0"
        ),
    )
    parser.add_argument(
        "--interpolation-steps",
        type=int,
        default=3,
        help=(
            "Number of interpolation frames inserted between "
            "distant conformations. Default: 3"
        ),
    )
    parser.add_argument(
        "--render",
        action="store_true",
        help=(
            "Run PyMOL and ffmpeg to render PNG frames and "
            "create animation.mp4."
        ),
    )
    parser.add_argument(
        "--representation",
        choices=["cartoon", "spheres", "sticks"],
        default="cartoon",
        help="PyMOL representation used for rendering. Default: cartoon",
    )
    parser.add_argument(
        "--pymol-command",
        default="pymol",
        help="PyMOL executable used with --render. Default: pymol",
    )
    parser.add_argument(
        "--fps",
        type=int,
        default=8,
        help="Frames per second for the MP4 created with --render. Default: 8",
    )
    parser.add_argument(
        "--width",
        type=int,
        default=1200,
        help="Rendered frame width in pixels. Default: 1200",
    )
    parser.add_argument(
        "--height",
        type=int,
        default=900,
        help="Rendered frame height in pixels. Default: 900",
    )
    return parser


# Main pipeline orchestration.
def main() -> None:
    """
    Run the complete protein-animation workflow from CLI input to outputs.

    The function validates arguments, gathers structures, optionally expands the
    list through RCSB sequence search, downloads and parses structures, aligns
    conformations, builds animation frames, writes output files, optionally
    renders the movie, and prints a concise run report for the user.
    """
    parser = build_arg_parser()
    args = parser.parse_args()

    # Validate simple numeric and dependency-related arguments before starting
    # network downloads or file generation.
    if args.rmsd_threshold <= 0:
        parser.error("--rmsd-threshold must be greater than 0")
    if args.interpolation_steps < 0:
        parser.error("--interpolation-steps must be 0 or greater")
    if args.fps <= 0:
        parser.error("--fps must be greater than 0")
    if args.width <= 0 or args.height <= 0:
        parser.error("--width and --height must be greater than 0")
    if args.max_hits <= 0:
        parser.error("--max-hits must be greater than 0")
    if args.auto_search and not args.query:
        parser.error("--auto-search requires --query PDB:CHAIN")
    try:
        normalize_identity_cutoff(args.identity_min)
    except ValueError as error:
        parser.error(str(error))

    try:
        pdb_chains = collect_pdb_chains(args)
    except ValueError as error:
        parser.error(str(error))

    args.output.mkdir(parents=True, exist_ok=True)

    try:
        # Pipeline order matters: structures must be selected and downloaded
        # before sequences can be extracted, aligned, ordered, and written.
        pdb_chains = expand_with_auto_search(args, pdb_chains)
        structure_files = download_structures(
            pdb_chains, args.raw_dir, overwrite=args.overwrite_downloads
        )
        extracted_chains = extract_chains(structure_files)
        aligned_chains = align_to_reference(
            extracted_chains, min_ca_atoms=args.min_ca_atoms
        )
        ordered_chains, rmsd_matrix, frame_order = order_aligned_chains(
            aligned_chains, args.order
        )
        animation_frames = build_animation_frames(
            ordered_chains,
            interpolate=args.interpolate,
            rmsd_threshold=args.rmsd_threshold,
            interpolation_steps=args.interpolation_steps,
        )
        output_paths = write_outputs(
            args.output,
            args,
            pdb_chains,
            structure_files,
            extracted_chains,
            aligned_chains,
            ordered_chains,
            rmsd_matrix,
            frame_order,
            animation_frames,
        )
        if args.render:
            # Rendering depends on external programs, so check for them before
            # attempting the longer PyMOL/ffmpeg workflow.
            if shutil.which(args.pymol_command) is None:
                raise RuntimeError(
                    f"PyMOL executable was not found: {args.pymol_command}"
                )
            if shutil.which("ffmpeg") is None:
                raise RuntimeError("ffmpeg executable was not found")
            render_animation(
                output_paths["pymol_script"],
                output_paths["frames_dir"],
                output_paths["mp4"],
                args.fps,
                args.pymol_command,
            )
    except requests.RequestException as error:
        parser.error(f"download failed: {error}")
    except RuntimeError as error:
        parser.error(str(error))
    except ValueError as error:
        parser.error(str(error))

    # Console output mirrors the main summary files so users can immediately see
    # what was processed and where the generated files were written.
    print("Structures selected:")
    for index, pdb_chain in enumerate(pdb_chains, start=1):
        print(f"  {index:02d}. {pdb_chain.label}")
    print(f"Output directory: {args.output.resolve()}")
    print("Downloaded/reused mmCIF files:")
    for structure_file in structure_files:
        print(
            f"  {structure_file.pdb_chain.label} -> {structure_file.cif_path}"
        )
    print("Extracted chains:")
    for extracted_chain in extracted_chains:
        print(
            f"  {extracted_chain.pdb_chain.label}: "
            f"{len(extracted_chain.residues)} residues, "
            f"sequence starts with {extracted_chain.sequence[:20]}"
        )
    reference_label = aligned_chains[0].extracted_chain.pdb_chain.label
    print(f"Structural alignment reference: {reference_label}")
    print("RMSD to reference:")
    for aligned_chain in aligned_chains:
        print(
            f"  {aligned_chain.extracted_chain.pdb_chain.label}: "
            f"RMSD {aligned_chain.rmsd_to_reference:.3f} A "
            f"using {aligned_chain.matched_ca_count} C-alpha atoms"
        )
    print(f"Frame order method: {args.order}")
    print("Frame order:")
    for frame_number, aligned_chain in enumerate(ordered_chains, start=1):
        original_index = frame_order[frame_number - 1] + 1
        frame_label = aligned_chain.extracted_chain.pdb_chain.label
        print(
            f"  frame {frame_number:02d}: "
            f"{frame_label} (input #{original_index})"
        )
    print("Pairwise RMSD matrix (A):")
    labels = [
        aligned_chain.extracted_chain.pdb_chain.label
        for aligned_chain in aligned_chains
    ]
    print("  " + "\t".join(["-"] + labels))
    for label, row in zip(labels, rmsd_matrix):
        values = "\t".join(f"{value:.3f}" for value in row)
        print(f"  {label}\t{values}")
    interpolated_count = sum(
        1 for frame in animation_frames if frame.is_interpolated
    )
    print(
        f"Animation frames prepared: {len(animation_frames)} "
        f"({interpolated_count} interpolated, "
        f"{len(animation_frames) - interpolated_count} original)"
    )
    if animation_frames:
        print(f"Atoms per frame: {len(animation_frames[0].atom_records)}")
    print("Output files:")
    for name, path in output_paths.items():
        print(f"  {name}: {path}")
    if args.render:
        print(f"Rendered animation: {output_paths['mp4']}")
    else:
        print(
            f"To render later: {args.pymol_command} -cq "
            f"{output_paths['pymol_script']}"
        )
        frame_pattern = output_paths["frames_dir"] / "frame_%04d.png"
        print(
            "Then create MP4 with: "
            f"ffmpeg -y -framerate {args.fps} -i {frame_pattern} "
            "-vf scale=trunc(iw/2)*2:trunc(ih/2)*2 "
            f"-pix_fmt yuv420p {output_paths['mp4']}"
        )


if __name__ == "__main__":
    main()
