from tree import *


def max_persistent(minsup, communities=None, tree=None, duplicates=False):
    if communities==None and tree==None:
        return
    minsup = int(minsup)
    if communities != None:
        tree = build_tree(communities, minsup)
    
    items = tree.nodes.keys()
    mfit = MFITree(tree.rank)
    
    return [c for c in psets(tree, minsup, mfit, duplicates)]



def psets(tree, minsup, mfit, duplicates):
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
    if not duplicates:
        largest_set = sorted(tree.cond_items+items, key=mfit.rank.get)
    else:
        largest_set = sorted(tree.cond_items+tree.items, key=mfit.rank.get)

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
            
            # Update largest set since it can no longer contain item
            if not duplicates:
                largest_set.remove(item)
            else:
                largest_set = [i for i in largest_set if i!=item]

            # Generate conditional tree and recurse
            cond_tree = tree.conditional_tree(item, minsup)
            for mfi in psets(cond_tree, minsup, mfit, duplicates):
                yield mfi
