import math
import itertools 
import collections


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
    tree.rank = rank
    for i,db in enumerate(databases):
        for itemset in db:
            itemset.sort(key=rank.get, reverse=True)
            tree.insert_itemset(itemset, set([i]))
    
    return tree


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


def max_persistent(minsup, databases=None, tree=None):
    if databases==None and tree==None:
        return
    if databases != None:
        tree = build_tree(databases, minsup)
        minsup = math.ceil(minsup*len(databases))
    else:
        minsup = math.ceil(minsup*len(tree.root.labels))

    mfit = MFITree(tree.rank)
    return list(psets(tree, minsup, mfit))


def discriminative(pclass, nclass, databases=None, tree=None, minsup=0, iterations=1):
    if databases==None and tree==None:
        return
    if databases != None:
        tree = build_tree(databases, 0)
        minsup = math.ceil(minsup*len(databases))
    else:
        minsup = math.ceil(minsup*len(tree.root.labels))
    
    if type(pclass) == list:
        pclass = set(pclass)
    if type(nclass) == list:
        nclass = set(nclass)

    global best_score, best_dset, best_labels, output

    output = set([])
    for i in range(iterations):
        used_labels = set([])
        while len(used_labels) < len(pclass)+len(nclass):
            lbound = probe(tree, pclass, nclass, used_labels, minsup) - 0.0000001
            best_score = lbound
            best_dset = set([])
            best_labels = set([])

            dsets(tree, pclass, nclass, used_labels, minsup)
            
            used_labels |= best_labels
            
            if best_score==lbound and len(used_labels)==0:
                return output

            if len(best_dset) > 0:
                output.add(tuple(best_dset))

    return list(output)


def psets(tree, minsup, mfit):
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
    items = sorted(tree.nodes.keys(), key=mfit.rank.get)
    mfi = tree.cond_items + items
    if tree.is_path:
        if not mfit.contains(mfi):
            mfi.reverse()
            mfit.cache = mfi
            mfit.insert_itemset(mfi)
            yield mfi
    else:
         # Check if the tree will produce a subset already produced
        if mfit.contains(mfi):
            return 
        
        # Create conditional tree for each item above the support threshold
        for item in items:
            if support(item, tree) >= minsup:
                cond_tree = tree.conditional_tree(item, minsup)
                for mfi in psets(cond_tree, minsup, mfit):
                    yield mfi
        


def dsets(tree, pclass, nclass, used_labels, minsup=0):
    global best_score, best_dset, best_labels
    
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
        
        if score > best_score:
            dset = tree.cond_items + [item]
            if tuple(dset) in output:
                score = -1
            else:
                best_score = score
                best_dset = dset
                best_labels = labels
        
        upperbound = ig_upperbound(len(pclass), len(nclass), psup, nsup)
        if upperbound > best_score:
            cond_tree = tree.conditional_tree(item, minsup)
            dsets(cond_tree, pclass, nclass, used_labels, minsup)


def probe(tree, pclass, nclass, used_labels, minsup=0, best_score=-1):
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
        if tuple(dset) in output:
            continue

        score[item] = information_gain(len(pclass), len(nclass), psup, nsup)

    if len(score) == 0:
        return best_score
    
    best_item = max(score, key=score.get)
    if score[best_item] < best_score:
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


def write_itemsets(itemsets, filename):
    """ Writes set of communities to a file. Each line will be a community with nodes separated by spaces. """
    with open(filename, 'w') as f:
        for itemset in itemsets:
            string = ""
            for i in range(len(itemset)):
                string += str(itemset[i])
                if not i == len(itemset)-1:
                    string += ","
            string += "\n"
            f.write(string)


def support(item, tree):
    return len(tree.labels(item))




class DPTree(object):
    def __init__(self, nlabels):
        self.nlabels = nlabels
        self.root = DPNode(None, set([]))
        self.nodes = collections.defaultdict(list)
        self.cond_items = []
        self.rank = {}


    def labels(self, item):
        labels = set([])
        for n in self.nodes[item]:
            labels |= n.labels
        return labels
    
    
    def conditional_tree(self, cond_item, minsup=0, pclass=None):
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
        labels = collections.defaultdict(set)
        for node in self.nodes[cond_item]:
            branch = node.itempath_to_root(reverse=True)
            branches.append(branch)
            for item in branch:
                labels[item] |= node.labels
        
        items = []
        if pclass == None:
            items = [item for item in labels if len(labels[item]) >= minsup]
        else:
            items = [item for item in labels if len(labels[item] & pclass) >= minsup]
        branches = [[item for item in b if item in items] for b in branches]

        cond_tree = DPTree(self.nlabels)
        for i,branch in enumerate(branches):
            cond_tree.insert_itemset(branch, self.nodes[cond_item][i].labels)
        cond_tree.cond_items = self.cond_items + [cond_item]
        cond_tree.rank = self.rank
        
        return cond_tree
    
    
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
        # Root will keep track of all labels in the tree
        self.root.labels |= labels
        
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
        

    @property
    def is_path(self):
        if len(self.root.children) > 1:
            return False
        for i in self.nodes:
            if len(self.nodes[i])>1 or len(self.nodes[i][0].children)>1:
                return False
        return True


    def write_dot(self):
        """ Writes the tree to a dot file for use in GraphViz. """
        with open("graph.dot", "w") as dotfile:
            dotfile.write("digraph G {\n\n")
            dotfile.write("margin=\"0,0\";\n")
            dotfile.write("node [fillcolor=gray]\n\n")
     
            nodes = []
            for item in self.nodes.keys():
                nodes += self.nodes[item]
            nodes.append(self.root)
            
            node_map = {}
            for i,node in enumerate(nodes):
                node_map[node] = i
                dotfile.write(str(i)+" [label=\""+str(node.item)+": {")
                for j,label in enumerate(node.labels):
                    dotfile.write(str(label))
                    if j < len(node.labels)-1:
                        dotfile.write(",")
                dotfile.write("}\", shape=circle]\n")
            dotfile.write("\n\n")
    
            for i,node in enumerate(nodes):
                parent = node.parent
                if not parent == None:
                    dotfile.write(str(node_map[parent])+"->"+str(i)+"\n")
    
            dotfile.write("\n\n}")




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
        node = self.parent
        while node.item != None:
            path.append(node.item)
            node = node.parent
        
        if reverse:
            path.reverse()
        
        return path

    
    def all_children(self):
        nodes = self.children.values()
        for child in nodes:
            nodes += child.all_children()
        return nodes




class MFITree(object):
    def __init__(self, rank):
        self.root = self.Node(None)
        self.nodes = collections.defaultdict(list)
        self.cache = None
        self.rank = rank
    
    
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
        The algorithm assumes that itemset is sorted according to self.rank.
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
