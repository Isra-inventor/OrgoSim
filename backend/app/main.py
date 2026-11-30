from pathlib import Path
from typing import List, Optional

from fastapi import FastAPI, HTTPException
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel

from app.analysis import analyze_graph
from app.chem import graph_to_3d, graph_to_molblock, smiles_to_molblock
from app.conformers import scan_dihedral
from app.reactions import predict_reaction, reagent_options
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
    wedge: Optional[str] = None        # "up" (solid wedge) or "down" (hashed), drawn from wedge_from
    wedge_from: Optional[int] = None


class GraphRequest(BaseModel):
    atoms: List[AtomIn]
    bonds: List[BondIn]


class PredictRequest(BaseModel):
    atoms: List[AtomIn]
    bonds: List[BondIn]
    reagent: str
    solvent: Optional[str] = None
    heat: bool = False
    site: Optional[int] = None      # id of the carbon that carries the halogen, when there are several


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


@app.get("/api/reactions/options")
def reaction_options():
    return reagent_options()


@app.post("/api/reactions/predict")
def reactions_predict(req: PredictRequest):
    data = req.model_dump()
    graph = {"atoms": data["atoms"], "bonds": data["bonds"]}
    return _run(predict_reaction, graph, data["reagent"], data["solvent"], data["heat"], data["site"])


# Serve the website itself. This must come after the API routes.
FRONTEND = Path(__file__).resolve().parents[2] / "frontend"
app.mount("/", StaticFiles(directory=FRONTEND, html=True), name="frontend")
