"""Neutral closed-shell organic torsion panels and actual single-point calculations."""
from hashlib import sha256
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem as A, rdMolTransforms as D
from pyscf import gto,scf,df,lib
from pyscf.mp import dfmp2
from tblite.interface import Calculator

# First four atoms form a flexible dihedral. No hydrogens in that quartet.
SMILES = ('CCCO', 'CCCN', 'CCOC', 'CCNC', 'OCCO', 'NCCO', 'FCCO', 'FCCF',
          'CCCCC', 'CCCCO', 'CCCCN', 'CCCOC', 'CCOCC', 'CCNCC', 'OCCCO',
          'OCCOC', 'NCCCO', 'FCCCO', 'CCCCF', 'CCCC=O')
ANGLES = (-155.,-68.,16.,82.,170.)
FACTOR = 627.5094740631


def key(j):
    return int.from_bytes(sha256(f'BO_BIO/4/{j}'.encode()).digest()[:4],'little') % (2**31-1)


def geometries(j):
    m = Chem.AddHs(Chem.MolFromSmiles(SMILES[j]))
    if Chem.GetFormalCharge(m) or any(a.GetNumRadicalElectrons() for a in m.GetAtoms()):
        raise ValueError('requires closed-shell neutral topology')
    numbers = np.array([a.GetAtomicNum() for a in m.GetAtoms()],np.int32)
    if numbers.sum()%2 or m.GetBondBetweenAtoms(1,2).GetBondTypeAsDouble()!=1:
        raise ValueError('topology')
    params = A.ETKDGv3()
    params.randomSeed = key(j)
    params.numThreads = 1
    if A.EmbedMolecule(m,params)!=0 or A.MMFFOptimizeMolecule(m,mmffVariant='MMFF94s',maxIters=2000)!=0:
        raise RuntimeError('initial embedding')
    scans = sorted(ANGLES,key=lambda theta:sha256(f'{j}/{theta}'.encode()).digest())
    mols, xyz, observed = [],[],[]
    for angle in scans:
        a = Chem.Mol(m)
        D.SetDihedralDeg(a.GetConformer(),0,1,2,3,angle)
        params = A.MMFFGetMoleculeProperties(a,mmffVariant='MMFF94s')
        force = A.MMFFGetMoleculeForceField(a,params)
        force.MMFFAddTorsionConstraint(0,1,2,3,False,angle-.1,angle+.1,10.)
        force.Initialize()
        if force.Minimize(maxIts=2500)!=0:
            raise RuntimeError(('relaxation',j,angle))
        actual = D.GetDihedralDeg(a.GetConformer(),0,1,2,3)
        if abs(actual-angle)>.25:
            raise ValueError('torsion outside tolerance')
        observed.append(actual)
        mols.append(a)
        xyz.append(a.GetConformer().GetPositions())
    return numbers,np.stack(xyz),mols,scans,observed


def predictors(numbers,xyz,mols):
    rows = []
    for pos,m in zip(xyz,mols,strict=True):
        row = []
        for method in ('GFN2-xTB','GFN1-xTB'):
            c = Calculator(method,numbers,pos/.529177210903,charge=0.,uhf=0)
            c.set('verbosity',0)
            c.set('accuracy',.1)
            c.set('max-iter',500)
            row.append(float(c.singlepoint().get('energy'))*FACTOR)
        params = A.MMFFGetMoleculeProperties(m,mmffVariant='MMFF94s')
        row.append(A.MMFFGetMoleculeForceField(m,params).CalcEnergy())
        rows.append(row)
    x = np.asarray(rows)
    if not np.isfinite(x).all():
        raise ArithmeticError('invalid predictions')
    return x-np.median(x,axis=0)


def orbitals(numbers,pos):
    if lib.num_threads()!=1:
        raise RuntimeError('set OMP_NUM_THREADS=1')
    mol = gto.M(atom=[(int(a),r) for a,r in zip(numbers,pos,strict=True)],unit='Angstrom',
                charge=0,spin=0,basis='cc-pvdz',max_memory=1800,verbose=0)
    mf = scf.RHF(mol).density_fit(auxbasis='cc-pvdz-jkfit')
    mf.conv_tol = 1e-9
    mf.max_cycle = 80
    mf.chkfile = None
    hf = float(mf.kernel())
    if not mf.converged or not np.isfinite(hf):
        raise ArithmeticError('SCF failure')
    p = dfmp2.DFMP2(mf)
    p.with_df = df.DF(mol,auxbasis='cc-pvdz-ri')
    occ,vir = p.split_mo_energy()[1:3]
    if min(vir)<=max(occ):
        raise ArithmeticError('nonpositive orbital gap')
    return p,hf,dict(nao=mol.nao_nr(),cycles=int(mf.cycles),gap=float(min(vir)-max(occ)))


def total(p,hf):
    corr = float(p.kernel(with_t2=False)[0])
    if not np.isfinite(corr):
        raise ArithmeticError('MP2 failure')
    return hf+corr
