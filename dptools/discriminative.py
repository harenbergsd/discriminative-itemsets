import math
from tree import *

# Global variables used in the algorithm
DSET = None
SCORE = None
LABELS = None
OUTPUT = None


def discriminative(pclass, nclass, communities=None, tree=None, minsup=0, iterations=1):
    global DSET, SCORE, LABELS, OUTPUT

    # Make sure input arguments are valid and convert them as needed
    if communities==None and tree==None:
        return
    if communities != None:
        tree = build_tree(communities, 0)
    minsup = minsup*len(tree.root.labels)
    
    if type(pclass) == list:
        pclass = set(pclass)
    if type(nclass) == list:
        nclass = set(nclass)

    OUTPUT = set([])
    for i in range(iterations):
        used_labels = set([])
        while len(used_labels) < len(pclass)+len(nclass):   # Every training instance must be covered
            # Determine lower bound on discrimination score
            lbound = probe(tree, pclass, nclass, used_labels, minsup) - 0.0000001
            
            # Reset variables for next run
            SCORE = lbound
            DSET = set([])
            LABELS = set([])
    
            # Determine next most discriminative pattern
            dsets(tree, pclass, nclass, used_labels, minsup)
            
            # Update labels to know which training instances are covered
            used_labels |= LABELS 

            if len(DSET) > 0:
                OUTPUT.add(tuple(DSET))

    return list(OUTPUT)


        
def dsets(tree, pclass, nclass, used_labels, minsup=0):
    global DSET, SCORE, LABELS
    
    items = tree.nodes.keys()
    for item in items:
        labels = tree.labels(item)
        psup = len(labels & pclass)
        nsup = len(labels & nclass)
        
        if psup+nsup < minsup:
            continue

        if labels.issubset(used_labels):
            continue

        score = information_gain(len(pclass), len(nclass), psup, nsup)
        
        if score > SCORE:
            dset = tree.cond_items + [item]
            if tuple(dset) in OUTPUT:
                score = -1
            else:
                SCORE = score
                DSET = dset
                LABELS = labels
        
        upperbound = ig_upperbound(len(pclass), len(nclass), psup, nsup)
        if upperbound > SCORE:  # Adding this item can possibly improve the discrimination score
            cond_tree = tree.conditional_tree(item, minsup)
            dsets(cond_tree, pclass, nclass, used_labels, minsup)



def probe(tree, pclass, nclass, used_labels, minsup=0, best_score=-1):
    """
    Fast greedy algorithm
    """
    global OUTPUT
    
    items = tree.nodes.keys()
    
    score = {}
    for item in items:
        labels = tree.labels(item)
        psup = len(labels & pclass)
        nsup = len(labels & nclass)
        
        if psup+nsup < minsup:
            continue
        if labels.issubset(used_labels):
            continue
        dset = tree.cond_items + [item]
        if tuple(dset) in OUTPUT:
            continue

        score[item] = information_gain(len(pclass), len(nclass), psup, nsup)
    
    if len(score) == 0: # None of the items were valid (e.g., due to minsup)
        return best_score
    
    best_item = max(score, key=score.get)
    if score[best_item] < best_score:   # Adding one item didn't improve the score, so end (because greedy) 
        return best_score
    else:
        cond_tree = tree.conditional_tree(best_item)
        return probe(cond_tree, pclass, nclass, used_labels, minsup, score[best_item])



def log2(n):
    if n == 0:
        return 0
    return math.log(n,2)



def entropy(m, n):
    tot = float(m + n)
    if tot == 0:
        return 0
    return -1*m/tot*log2(m/tot) - n/tot*log2(n/tot)



def information_gain(gp, gm, gpg, gmg):
    g = float(gp + gm)
    return entropy(gp, gm) - (gpg+gmg)/g*entropy(gpg, gmg) - (g-gpg-gmg)/g*entropy(gp-gpg, gm-gmg)



def ig_upperbound(gp, gm, gpg, gmg):
    g = float(gp + gm)
    ig1 = entropy(gp, gm) - (g-gpg)/g * entropy(gp-gpg, gm)
    ig2 = entropy(gp, gm) - (g-gmg)/g * entropy(gp, gm-gmg)
    return max(ig1, ig2)
