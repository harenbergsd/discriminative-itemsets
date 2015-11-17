"""
A pure python implementation of the FP-growth and FPmax algorithm.
"""

import math
import argparse
import itertools 
import collections
import bitarray as ba


__author__ = "Steve Harenberg <harenbergsd@gmail.com>"


def build_tree(databases, minsup):
    """ 
    Creates an DPTree for the given itemsets and minimum support.
    
    Parameters
    ----------
    itemsets : list of lists of strings
    minsup : int
        The minimum support threshold.

    Returns 
    -------
    tree : DPTree
    rank : dictionary
        Maps each item (string) to an int to define an ordering.
    """
    count = collections.defaultdict(int)
    for item in itertools.chain.from_iterable([itemset for db in databases for itemset in db]):
        count[item] += 1
    items = sorted([item for item in count if count[item] >= minsup], key=count.get)
    rank = {item:i for i,item in enumerate(items)}
    databases = [[[item for item in itemset if item in rank] for itemset in db] for db in databases]
    
    nlabels = len(databases)
    tree = DPTree(nlabels)
    for i,db in enumerate(databases):
        for itemset in db:
            itemset.sort(key=rank.get, reverse=True)
            labels = nlabels*ba.bitarray("0")
            labels[i] = 1
            tree.insert_itemset(itemset, labels)
    
    return tree, rank


def itemsets_from_file(filename):
    """
    Returns all the itemsets (as a list of lists of strings) from a given file.

    The text file should have each itemset on one line with spaces between individual items, e.g.:
        1 20 13
        2 5 6 123
        1
        2 3
    """
    with open(filename, "r") as fin:
        itemsets = [[item for item in line.strip().split()] for line in fin]
    return itemsets


def maximal_discrim_itemsets(databases, minsup, pclass, dthresh, nclasses):
    """ Initiates the fpmax algorithm """
    minsup = math.ceil(minsup*len(pclass))
    tree, rank = build_tree(databases, minsup)
    mfit = MFITree()
    mfit.rank = rank
    
    pclass = list_to_bitarray(tree.nlabels, pclass)
    nclasses = [list_to_bitarray(tree.nlabels, nclass) for nclass in nclasses]
    
    for mfi in dpmax(tree, minsup, pclass, dthresh, nclasses, mfit):
        yield mfi


def dpmax(tree, minsup, pclass, dthresh, nclasses, mfit):
    """
    Performs the fpmax algorithm on the given tree to yield all *maximal* frequent itemsets. 

    Parameters
    ----------
    tree : DPTree
    minsup : int
    mfit : MFITree
        Keeps track of what itemsets have already been output.

    Yields
    ------
    lists of strings
        *Maximal* Set of items that has occurred in minsup itemsets.
    """
    # Check if the tree will produce a subset already produced
    maxset = tree.cond_items + sorted(tree.nodes.keys(), key=mfit.rank.get)
    if mfit.contains(maxset):
        return 
    
    # Yield all MFIs from the given tree
    items = sorted(tree.nodes.keys(), key=mfit.rank.get)
    if tree.is_path:
        mfi = get_discrim(tree, dthresh, pclass, nclasses)
        if not mfit.contains(mfi):
            mfi.reverse()
            mfit.insert_itemset(mfi)
            mfit.cache = mfi
            yield mfi
    else:
        for item in items:
            if support(item, tree, pclass) >= minsup:
                cond_tree = tree.conditional_tree(item, minsup, pclass)
                for mfi in dpmax(cond_tree, minsup, pclass, dthresh, nclasses, mfit):
                    yield mfi


def get_discrim(tree, dthresh, pclass, nclasses):
    """ docstring """
    node = tree.leaf
    while node != None:
        pfreq = float((node.labels & pclass).count())/pclass.count()
        
        is_valid = True
        for nclass in nclasses:
            nfreq = float((node.labels & nclass).count())/nclass.count()
            if nfreq != 0:
                score = (pfreq)/(nfreq)
            else:
                score = pfreq/0.00000000001
            if score < dthresh:
                is_valid = False
                break

        if is_valid:
            if node == tree.root:
                return tree.cond_items + node.itempath_to_root()
            return tree.cond_items + [node.item] + node.itempath_to_root()

        node = node.parent

    return []
    

def support(item, tree, clabels):
    labels = tree.nlabels*ba.bitarray("0")
    for n in tree.nodes[item]:
        labels |= n.labels
    return (labels & clabels).count()


def list_to_bitarray(size, L):
    barray = size*ba.bitarray("0")
    for i in L:
        barray[i] = 1
    return barray


class DPTree(object):
    def __init__(self, nlabels):
        self.nlabels = nlabels
        self.root = DPNode(None, nlabels*ba.bitarray("0"))
        self.leaf = self.root
        self.nodes = collections.defaultdict(list)
        self.cond_items = []
    
    
    def conditional_tree(self, cond_item, minsup, pclass):
        """ 
        Creates and returns the subtree of self conditioned on cond_item.
        
        Parameters
        ----------
        cond_item : int | str
            Item that the tree (self) will be conditioned on.
        minsup : int 
            Minimum support threshold.

        Returns
        -------
        cond_tree : DPTree
        """
        branches = []
        labels = collections.defaultdict(lambda: self.nlabels*ba.bitarray("0"))
        for node in self.nodes[cond_item]:
            branch = node.itempath_to_root(reverse=True)
            branches.append(branch)
            for item in branch:
                labels[item] |= node.labels
        
        items = set([item for item in labels if (labels[item] & pclass).count() >= minsup])
        branches = [[item for item in b if item in items] for b in branches]

        cond_tree = DPTree(self.nlabels)
        for i,branch in enumerate(branches):
            cond_tree.insert_itemset(branch, self.nodes[cond_item][i].labels)
        cond_tree.cond_items = self.cond_items + [cond_item]
        
        return cond_tree
    
    
    def insert_itemsets(self, itemsets, labels, count=1):
        """ 
        docstring
        """
        # Convert labels to bitarray if given as a list
        if type(labels) == list:
            labels = list_to_bitarray(self.nlabels, labels)

        for itemset in itemsets:
            self.insert_itemset(itemset, labels, count)


    def insert_itemset(self, itemset, labels, count=1):
        """ 
        Inserts a list of items into the tree.
        
        Parameters
        ----------
        itemset : list 
            Items that will be inserted into the tree.
        count : int
            The number of occurrences of the itemset.
        """
        # Convert labels to bitarray if given as a list
        if type(labels) == list:
            labels = list_to_bitarray(self.nlabels, labels)
       
        # Root will keep track of all labels in the tree
        self.root.labels |= labels
        
        # If len is 0, nothing to insert
        if len(itemset) == 0:
            return
        
        # Follow existing path in tree as long as possible
        index = 0
        node = self.root
        for item in itemset:
            if item in node.children:
                child = node.children[item]
                child.labels |= labels
                node = child
                index += 1
            else:
                break
        
        # Insert any remaining items
        for item in itemset[index:]:
            child_node = DPNode(item, labels.copy(), node)
            self.nodes[item].append(child_node)
            node = child_node
            self.leaf = node
        
    

    @property
    def is_path(self):
        if len(self.root.children) > 1:
            return False
        for i in self.nodes:
            if len(self.nodes[i])>1 or len(self.nodes[i][0].children)>1:
                return False
        return True




class DPNode(object):
    def __init__(self, item, labels, parent=None):
        self.item = item    
        self.labels = labels
        self.parent = parent
        self.children = collections.defaultdict(DPNode)
        
        if parent != None:
            parent.children[item] = self


    def itempath_to_root(self, reverse=False):
        """ Returns the top-down sequence of items from self to (but not including) the root node. """
        path = []
        if self.item == None:
            return path
        
        node = self.parent
        while node.item != None:
            path.append(node.item)
            node = node.parent
        
        if reverse:
            path.reverse()
        
        return path




class MFITree(object):
    def __init__(self):
        self.root = self.Node(None)
        self.nodes = collections.defaultdict(list)
        self.cache = None
        self.rank = {}
    
    
    def insert_itemset(self, itemset, count=1):
        """ 
        Inserts a list of items into the tree.
        
        Parameters
        ----------
        itemset : list 
            Items that will be inserted into the tree.
        count : int
            The number of occurrences of the itemset.
        """
        if len(itemset) == 0:
            return
        
        # Follow existing path in tree as long as possible
        index = 0
        node = self.root
        for item in itemset:
            if item in node.children:
                child = node.children[item]
                node = child
                index += 1
            else:
                break
        
        # Insert any remaining items
        for item in itemset[index:]:
            child_node = self.Node(item, count, node)
            self.nodes[item].append(child_node)
            node = child_node

    
    def contains(self, itemset):
        """
        Checks if this tree contains itemset in one of its branches. 
        The algorithm assumes that  itemset is sorted according to self.rank.
        """
        if itemset==[] or itemset==None:
            return True

        if self.cache != None:
            i = 0
            for item in reversed(self.cache):
                if self.rank[itemset[i]] < self.rank[item]:
                    break
                if itemset[i] == item:
                    i += 1
                if i == len(itemset):
                    return True
                
        for basenode in self.nodes[itemset[0]]:
            i=0
            node = basenode
            while node.item != None:
                if self.rank[itemset[i]] < self.rank[node.item]:
                    break
                if itemset[i] == node.item:
                    i += 1
                if i == len(itemset):
                    return True
                node = node.parent
        return False
    
    
    class Node(object):
        def __init__(self, item, count=1, parent=None):
            self.item = item    
            self.parent = parent
            self.children = collections.defaultdict(MFITree.Node)
            
            if parent != None:
                parent.children[item] = self
