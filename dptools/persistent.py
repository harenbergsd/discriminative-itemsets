from tree import *


def max_persistent(minsup, communities=None, tree=None):
    if communities==None and tree==None:
        return
    if communities != None:
        tree = build_tree(communities, minsup)
    minsup = minsup*len(tree.root.labels)
    
    items = tree.nodes.keys()
    mfit = MFITree(tree.rank)
    
    return [c for c in psets(tree, minsup, mfit)]



def psets(tree, minsup, mfit):
    """
    Parameters
    ----------
    tree : DPTree
    minsup : int
    mfit : MFITree
        Keeps track of what itemsets have already been output.

    Yields
    ------
    lists of strings
        *Maximal* Set of nodes that has occurred in minsup communities (across graphs).
    """
    items = tree.nodes.keys()
    largest_set = sorted(tree.cond_items+items, key=mfit.rank.get)
    if tree.is_path:
        if not mfit.contains(largest_set):
            largest_set.reverse()
            mfit.cache = largest_set
            mfit.insert_itemset(largest_set)
            yield largest_set
    else:
        # Loop over each item in tree creating another conditional tree
        items.sort(key=tree.rank.get)
        for item in items:
            # Check if the tree will produce a subset already produced
            if mfit.contains(largest_set):
                return 
            largest_set.remove(item)
            cond_tree = tree.conditional_tree(item, minsup)
            for mfi in psets(cond_tree, minsup, mfit):
                yield mfi
