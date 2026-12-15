"""Convenience exports of all 100 fixed geometries and their energies."""
from rdkit import Chem
from .audit import ROOT, load, write
from .chem import FACTOR


def main():
    data = load()
    energies = []
    pt = Chem.GetPeriodicTable()
    with (ROOT/'scans.xyz').open('w') as f:
        for panel,arms in data.items():
            r = arms['full']
            y = {s['i']:s for s in r['steps']}
            for i,xyz in enumerate(r['xyz']):
                a,b,c = r['x'][i]
                selected = [v['i'] for v in arms['robust']['steps']]
                energies.append(dict(panel=panel,smiles=r['smiles'],item=i,
                                     target_deg=r['target'][i],angle_deg=r['angles'][i],
                                     gfn2_centered_kcal=a,gfn1_centered_kcal=b,mmff94s_centered_kcal=c,
                                     rhf_Eh=y[i]['hf'],mp2_Eh=y[i]['energy'],
                                     mp2_delta_kcal=(y[i]['energy']-min(z['energy'] for z in y.values()))*FACTOR,
                                     minimax_step=selected.index(i)+1 if i in selected else ''))
                print(len(xyz),file=f)
                print(f"panel={panel} item={i} smiles={r['smiles']} unit=angstrom charge=0 spin=0",file=f)
                for number,pos in zip(r['numbers'],xyz,strict=True):
                    print(pt.GetElementSymbol(number),*pos,file=f)
    write(ROOT/'energies.csv',energies)


if __name__=='__main__':
    main()
