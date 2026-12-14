from pathlib import Path
from src.gpr_transfer import has_gene_token, replace_gene_token
import cobra
import pandas as pd
from tqdm import tqdm
import gc
def str_chanege_for_gpr(old_gpr,oldgene,newgenes):
    new_gpr=''
    oldgprcell=old_gpr.split(' or ')
    gprcell=[]
    for a in oldgprcell:
        if has_gene_token(a, oldgene):
            for genes in newgenes:
                if 'and' in a:
                    gprcell.append('('+replace_gene_token(a, oldgene, genes).replace('(','').replace(')','')+')')
                else:
                    gprcell.append(replace_gene_token(a, oldgene, genes).replace('(', '').replace(')', ''))
        else:
            if 'and' in a:
                gprcell.append('('+a.replace('(','').replace(')','')+')')
            else:
                gprcell.append(a.replace('(', '').replace(')', ''))
    new_gpr=' or '.join(list(set(gprcell)))
    return new_gpr


def get_complex(leftreactions,homodict):
    complexdict={}
    for reaction in tqdm(leftreactions,'preparing other reactions'):
        gprori=reaction.gene_reaction_rule
        for gene in list(reaction.genes):
            try:
                gprori=str_chanege_for_gpr(gprori,gene.id,homodict[gene.id])
            except:
                gprori=str_chanege_for_gpr(gprori,gene.id,['None'])
        complexdict[reaction.id]=[gpr.replace('(','').replace(')','') for gpr in gprori.split(' or ')]
    return complexdict

def modelbuild(refmodel, name, mincomp=0.8, *, work_dir=None):
    work_dir = Path(work_dir) if work_dir is not None else Path("working") / name
    tarname = name
    tarmod = cobra.io.load_yaml_model(work_dir / f'model1{name}.yml')
    print('imported target model')
    # if refmodel=='yeast-GEM.xml' or refmodel=='Sco-GEM.xml' or refmodel=='Human-GEM.xml' or refmodel=='iSynCJ816.xml' or refmodel=='universal-GEM.xml':
    ymod = cobra.io.read_sbml_model(str(Path('models') / refmodel))
    # if refmodel=='iML1515.json':
    #     ymod=cobra.io.load_json_model(f'models/{refmodel}')
    tarmodel = cobra.Model(f'{name}-GEM')
    homos = pd.read_excel(work_dir / f'matrix_homolog{name}.xlsx')
    addedreactions=[reaction.id for reaction in tarmod.reactions]
    leftreactions=[]
    complexdict={}
    for reaction in tqdm(ymod.reactions,'finding left reactions'):
        if reaction.id in addedreactions:
            continue
        if 'and' in reaction.gene_reaction_rule:
            leftreactions.append(reaction)
    homos.columns = ['number', 'refmodelgene', 'tarmodelgene']
    homodict={}
    for groups in homos.groupby('refmodelgene'):
        try:
            homodict[groups[0]]=list(groups[1]['tarmodelgene'])#can change it to choose the best one to confirm the length of gpr
        except KeyError:
            homodict[groups[0]] = list(groups[1]['tarmodelgene'])
    # Keep draft order and let COBRA install shared metabolite rows in one pass.
    tarmodel.add_reactions(list(tarmod.reactions))
    del tarmod
    complexdict=get_complex(leftreactions,homodict)
    complextruedict={}
    for key,gpr in tqdm(complexdict.items(),'adding complex'):
        complextruedict[key]=[]
        for gprs in gpr:
            if gprs.split(' and ').count('None')<=(1-mincomp)*len(gprs.split(' and '))+1e-5:
                complextruedict[key].append('('+' and '.join([x for x in gprs.split(' and ') if x != 'None'])+')')
        if complextruedict[key]==[]:
            complextruedict.pop(key)
    del complexdict
    toaddreactions=[]
    gc.collect()
    for key in tqdm(complextruedict.keys(),'changing gpr'):
        rxn1=ymod.reactions.get_by_id(key)
        if len(complextruedict[key])>1:
            rxn1.gene_reaction_rule=' or '.join(complextruedict[key])
        else:
            rxn1.gene_reaction_rule=complextruedict[key][0][1:-1]
        toaddreactions.append(rxn1)
    print(toaddreactions)
    print(f'added complexes {len(toaddreactions)}')
    tarmodel.add_reactions(toaddreactions)
    tarmodel.objective=ymod.objective
    fba = tarmodel.optimize()
    cobra.io.save_yaml_model(tarmodel, work_dir / f'model2{tarname}.yml')
