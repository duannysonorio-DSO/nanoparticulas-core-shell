import argparse
import itertools
import os
import shutil
import sys

import numpy as np
from ase.cluster import Octahedron
from ase.data import atomic_numbers, reference_states
from ase.io import write

ARQUIVOS_BASE = ["INCAR", "KPOINTS", "job_c.sh", "job_t.sh", "vdw_kernel.bindat"]
SUFIXOS_POT = ["", "_sv", "_pv", "_s", "_h", "_d"]
CORES = {"1shel": 38, "2shel": 14}


def dist_vizinho(el):
    ref = reference_states[atomic_numbers[el]]
    if ref is None or "a" not in ref:
        sys.exit(f"o ase nao tem a rede do {el}, passe com --a {el}=valor")
    a = ref["a"]
    sim = ref["symmetry"]
    if sim == "fcc":
        return a / np.sqrt(2)
    if sim == "bcc":
        return a * np.sqrt(3) / 2
    if sim == "hcp":
        return a
    if sim == "diamond":
        return a * np.sqrt(3) / 4
    if sim == "sc":
        return a
    sys.exit(f"rede {sim} do {el} nao suportada, passe com --a {el}=valor")


def indices_core(base, n):
    r = np.linalg.norm(base.positions - base.positions.mean(axis=0), axis=1)
    ordem = np.argsort(r)
    if r[ordem[n]] - r[ordem[n - 1]] < 0.1:
        sys.exit(f"nao da pra separar um core de {n} atomos")
    return ordem[:n]


def acha_potcar(pp, el):
    for suf in SUFIXOS_POT:
        f = os.path.join(pp, el + suf, "POTCAR")
        if os.path.isfile(f):
            return f
    return None


def escreve_potcar(dest, elementos, pp):
    with open(dest, "w", newline="\n") as fo:
        for el in elementos:
            with open(acha_potcar(pp, el)) as fi:
                fo.write(fi.read())


def cria_pastas(pasta, np_atoms, elementos, args):
    pri = os.path.join(pasta, "pristina")
    ads = os.path.join(pasta, "ads")
    vacuo = args.caixa - np.ptp(np_atoms.positions, axis=0).max()
    if vacuo < 10:
        print(f"  aviso: so {vacuo:.1f} A de vacuo em {pasta}, aumente a --caixa")
    os.makedirs(pri, exist_ok=True)
    os.makedirs(ads, exist_ok=True)
    write(os.path.join(pri, "POSCAR"), np_atoms, format="vasp", sort=True)
    escreve_potcar(os.path.join(pri, "POTCAR"), elementos, args.pp)
    escreve_potcar(os.path.join(ads, "POTCAR"), elementos + ["H"], args.pp)
    for arq in ARQUIVOS_BASE:
        f = os.path.join(args.base, arq)
        if os.path.isfile(f):
            shutil.copy2(f, pri)
            shutil.copy2(f, ads)


def main():
    ap = argparse.ArgumentParser(description="gera as NPs de 116 atomos (puras e core@shell) com a rede de cada metal")
    ap.add_argument("metais", nargs="+", help="ex: Ti Zr Nb")
    ap.add_argument("--saida", default=".", help="pasta onde criar as NPs")
    ap.add_argument("--base", default=".", help="pasta com INCAR, KPOINTS, jobs e vdw_kernel.bindat")
    ap.add_argument("--pp", default=os.environ.get("VASP_POTPAW"), help="pasta potpaw_PBE (padrao: variavel VASP_POTPAW)")
    ap.add_argument("--caixa", type=float, default=25.0, help="aresta da caixa cubica (A)")
    ap.add_argument("--a", nargs="*", default=[], help="parametro de rede fcc na mao, ex: Zr=4.52")
    args = ap.parse_args()
    if not args.pp or not os.path.isdir(args.pp):
        sys.exit("defina a pasta dos POTCAR com --pp ou com a variavel VASP_POTPAW")
    for el in args.metais + ["H"]:
        if acha_potcar(args.pp, el) is None:
            sys.exit(f"nao achei POTCAR do {el} em {args.pp}")

    a_fcc = {el: float(v) for el, v in (item.split("=") for item in args.a)}
    for el in args.metais:
        if el not in a_fcc:
            a_fcc[el] = dist_vizinho(el) * np.sqrt(2)

    base = Octahedron("Cu", length=6, cutoff=2, latticeconstant=1.0)
    assert len(base) == 116
    core = {k: indices_core(base, n) for k, n in CORES.items()}

    for c, s in itertools.product(args.metais, args.metais):
        if c == s:
            atoms = base.copy()
            atoms.positions *= a_fcc[c]
            atoms.numbers[:] = atomic_numbers[c]
            atoms.set_cell([args.caixa] * 3)
            atoms.center()
            cria_pastas(os.path.join(args.saida, f"NP{c}"), atoms, [c], args)
            print(f"NP{c}: a = {a_fcc[c]:.3f} A")
            continue
        for nome, idx in core.items():
            n_core = len(idx)
            a = (n_core * a_fcc[c] + (len(base) - n_core) * a_fcc[s]) / len(base)
            atoms = base.copy()
            atoms.positions *= a
            atoms.numbers[:] = atomic_numbers[s]
            atoms.numbers[idx] = atomic_numbers[c]
            atoms.set_cell([args.caixa] * 3)
            atoms.center()
            cria_pastas(os.path.join(args.saida, f"NP{c}@{s}", f"116atm_{nome}"), atoms, sorted([c, s]), args)
            print(f"NP{c}@{s} {nome}: {n_core} {c} + {len(base) - n_core} {s}, a = {a:.3f} A")


if __name__ == "__main__":
    main()
