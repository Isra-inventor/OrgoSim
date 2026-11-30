from pathlib import Path
from typing import List

from fastapi import FastAPI, HTTPException
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel

from app.analysis import analyze_graph
from app.chem import graph_to_3d, graph_to_molblock, smiles_to_molblock
from app.conformers import scan_dihedral
from app.resonance import analyze_resonance
from app.stereo import enumerate_stereoisomers

app = FastAPI(title="OrgoSim")


class MoleculeRequest(BaseModel):
    smiles: str


class AtomIn(BaseModel):
    id: int
    element: str
    x: float = 0
    y: float = 0
    charge: int = 0
    lone_pairs: int = 0  # kept for display; RDKit works out lone pairs from valence


class BondIn(BaseModel):
    a: int
    b: int
    order: int = 1


class GraphRequest(BaseModel):
    atoms: List[AtomIn]
    bonds: List[BondIn]


class ScanRequest(BaseModel):
    atoms: List[AtomIn]
    bonds: List[BondIn]
    a: int
    b: int


@app.post("/api/molecule")
def molecule(req: MoleculeRequest):
    molblock = smiles_to_molblock(req.smiles)
    if molblock is None:
        raise HTTPException(status_code=422, detail="Could not build that molecule")
    return {"molblock": molblock}


@app.post("/api/molecule/graph")
def molecule_from_graph(req: GraphRequest):
    try:
        return graph_to_3d(req.model_dump())
    except ValueError as error:
        raise HTTPException(status_code=422, detail=str(error))


@app.post("/api/analyze")
def analyze(req: GraphRequest):
    try:
        return analyze_graph(req.model_dump())
    except ValueError as error:
        raise HTTPException(status_code=422, detail=str(error))


def _run(function, *args):
    try:
        return function(*args)
    except ValueError as error:
        raise HTTPException(status_code=422, detail=str(error))


@app.post("/api/resonance")
def resonance(req: GraphRequest):
    return _run(analyze_resonance, req.model_dump())


@app.post("/api/stereoisomers")
def stereoisomers(req: GraphRequest):
    return _run(enumerate_stereoisomers, req.model_dump())


@app.post("/api/scan")
def scan(req: ScanRequest):
    data = req.model_dump()
    return _run(scan_dihedral, {"atoms": data["atoms"], "bonds": data["bonds"]}, data["a"], data["b"])


# Serve the website itself. This must come after the API routes.
FRONTEND = Path(__file__).resolve().parents[2] / "frontend"
app.mount("/", StaticFiles(directory=FRONTEND, html=True), name="frontend")
