# nanoparticulas-core-shell

Script que gera as nanoparticulas de 116 atomos (octaedro truncado fcc), puras e core@shell, ja com as pastas prontas pro VASP.

## Como funciona

- a forma é sempre a mesma: `Octahedron(length=6, cutoff=2)` do ASE, com 116 atomos
- cada NP usa o parametro de rede do proprio metal. Como Ti e Zr sao hcp e o Nb é bcc, o script pega a distancia de primeiro vizinho do bulk (dados do ASE) e monta o fcc com essa mesma distancia
- nas core@shell o parametro de rede é a media dos dois metais pesada pelo numero de atomos (lei de Vegard)
- o core sao os atomos mais perto do centro:
  - `116atm_1shel`: core de 38 atomos + 78 na casca (1 camada)
  - `116atm_2shel`: core de 14 atomos + 102 na casca (2 camadas)
- faz todas as combinações dos metais dados: as puras (`NPTi`) e as core@shell (`NPNb@Ti`, core@casca)

Cada NP ganha uma pasta `pristina` com POSCAR e POTCAR e uma pasta `ads` com o POTCAR com H no final (o POSCAR com o H sai depois do script de adsorção). As duas recebem também INCAR, KPOINTS, job_c.sh, job_t.sh e vdw_kernel.bindat, se estiverem na pasta base.

## Instalação

```
pip install numpy ase
```

## Uso

Defina a pasta dos POTCAR:

```
export VASP_POTPAW=/caminho/para/potpaw_PBE
```

no Windows (PowerShell):

```
$env:VASP_POTPAW = "C:\caminho\para\potpaw_PBE"
```

e rode:

```
python gera_nps.py Ti Zr Nb --saida nanoparticulas --base arquivos_base
```

Opções:

- `--saida` onde criar as NPs (padrão: pasta atual)
- `--base` pasta com INCAR, KPOINTS, jobs e vdw_kernel.bindat
- `--pp` pasta dos POTCAR, se nao quiser usar a variavel
- `--caixa` aresta da caixa cubica em A (padrão 25)
- `--a` parametro de rede fcc na mao, ex: `--a Zr=4.52 Ti=4.17`

## Obs

- o POTCAR de cada elemento é procurado na ordem `X`, `X_sv`, `X_pv`, `X_s`, `X_h`, `X_d`
- se o vacuo na caixa ficar menor que 10 A o script avisa
- o ASE nao tem rede fcc/bcc/hcp pro Mn e pro Hg, entao eles precisam do `--a` (ex: `--a Mn=3.86 Hg=4.229`)
- nao coloque POTCAR no git (ja ta no .gitignore)
