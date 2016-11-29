import math
import itertools 
import collections
import networkx as nx


__author__ = "Steve Harenberg <harenbergsd@gmail.com>"


def build_tree(communities, minsup=0):
    """ 
    Creates an DPTree for the given itemsets and minimum support.
    
    Parameters
    ----------
    communities: triple nested list of strings
        list of communities (lists of strings) for each graph
    minsup : int
        The minimum support threshold.

    Returns 
    -------
    tree : DPTree
    rank : dictionary
        Maps each node (string) to an int to define an ordering.
    """
    ngraphs = len(communities)

    # Find total number of appearances of every node
    count = collections.defaultdict(int)
    for i in range(ngraphs):
        for community in communities[i]:
            for v in community:
                count[v] += 1
    
    # Rank nodes so that low appearance comes first
    nodes = sorted([v for v in count if count[v] >= minsup], key=count.get)
    rank = {v:i for i,v in enumerate(nodes)}    # break up any ties
    
    # Insert all communities into DPTree
    tree = DPTree()
    tree.rank = rank
    tree.cond_labels = set(range(ngraphs))
    for i in range(ngraphs):
        for community in communities[i]:
            comm = sorted([v for v in community if v in rank], key=rank.get, reverse=True)
            tree.insert_itemset(comm, {i})
    
    return tree


def max_persistent(graph, minsup, communities=None, tree=None):
    if communities==None and tree==None:
        return
    if communities != None:
        tree = build_tree(communities, minsup)
    minsup = minsup*len(tree.root.labels)
    
    items = tree.nodes.keys()
    graph = graph.subgraph(items)    # make a copy of the graph
    mfit = MFITree(tree.rank)
    
    return [c for c in psets(tree, graph, minsup, mfit)]




def psets(tree, graph, minsup, mfit):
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
    # When we have a path, we take the connect components, rather than the whole path
    if tree.is_path:
        for G in nx.connected_component_subgraphs(graph):
            mfi = sorted(tree.cond_items+G.nodes(), key=mfit.rank.get)
            if not mfit.contains(mfi):
                mfi.reverse()
                mfit.cache = mfi
                mfit.insert_itemset(mfi)
                yield mfi
    else:
        nodes = sorted(tree.nodes.keys(), key=tree.rank.get)
        
        # Check if the tree will produce a subset already produced
        # TODO: Should I check all connected components of G instead?
        mfi = sorted(tree.cond_items + nodes, key=mfit.rank.get)
        if mfit.contains(mfi):
            return 
        
        
        newgraph = nx.Graph()
        if len(tree.cond_items) == 0:
            ok = set(tree.rank.keys())
        else:
            ok = set(graph[tree.cond_items[-1]])
        done = set()
        for node in reversed(nodes):
            if node in ok:
                print node
                newgraph.add_node(node)
                for v in graph[node]:
                    if v in done:
                        continue
                    print "  "+v
                    inter = graph[node][v]["labels"] & tree.cond_labels
                    newgraph.add_edge(node, v, labels=inter)
                    if len(newgraph[node][v]) >= minsup:
                        ok.add(v)
            done.add(node)
        print ok
        # TODO: loop through edges make sure over minsup
        # TODO: can I only use one graph and keep removing onde?
        exit()
        


        ## Create conditional tree for each item above the support threshold
        #for item in nodes:
        #    cond_tree = tree.conditional_tree(item, minsup)
        #    cond_tree.cond_labels = edge_labels.copy()
        #    for mfi in psets(cond_tree, minsup, mfit, elabels):
        #        yield mfi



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
            print "lbound = "+str(lbound)
            best_score = lbound
            best_dset = set([])
            best_labels = set([])

            dsets(tree, pclass, nclass, used_labels, minsup, "")
            
            used_labels |= best_labels
            
            if best_score==lbound and len(used_labels)==0:
                return output

            if len(best_dset) > 0:
                print best_dset, best_score, len(best_labels&pclass), len(best_labels&nclass)
                output.add(tuple(best_dset))

    return list(output)


        


def dsets(tree, pclass, nclass, used_labels, minsup=0, space=""):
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
            #print space + str(item) +":"+str(upperbound)+", "+str(best_score)+", "+str(score)
            cond_tree = tree.conditional_tree(item, minsup)
            dsets(cond_tree, pclass, nclass, used_labels, minsup, space+"\t")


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


class DPTree(object):
    def __init__(self):
        self.root = DPNode(None, set([]))
        self.nodes = collections.defaultdict(list)
        self.cond_items = []
        self.cond_labels = set([])
        self.rank = {}


    def labels(self, item):
        labels = set([])
        for n in self.nodes[item]:
            labels |= n.labels
        return labels
    
    
    def support(self, item):
        return len(self.labels(item))
    
    
    def edge_labels(self, item, elabels):
        labels = set([])
        for v in self.cond_items:
            edge = (v, item)
            if item < v:
                edge = (item, v)
            labels |= elabels[edge]
        return labels 
    
    
    def conditional_tree(self, cond_item, minsup=0):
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
        count = collections.defaultdict(int)
        for node in self.nodes[cond_item]:
            branch = node.itempath_to_root(reverse=True)
            branches.append(branch)
            for item in branch:
                labels[item] |= node.labels
                count[item] += node.count
        
        lcount = {item:len(labels[item]) for item in labels}
        items = [item for item in lcount if lcount[item] >= minsup]
        branches = [sorted([item for item in b if item in items], key=count.get, reverse=True) for b in branches]
        #branches = [sorted([item for item in b if item in items], key=lcount.get, reverse=True) for b in branches]

        cond_tree = DPTree()
        items.sort(key=count.get)
        rank = {item:i for i,item in enumerate(items)}
        cond_tree.rank = rank

        for i,branch in enumerate(branches):
            cond_labels = self.nodes[cond_item][i].labels
            cond_count = self.nodes[cond_item][i].count
            cond_tree.insert_itemset(branch, cond_labels, cond_count)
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
                child.count += count
                node = child
                index += 1
            else:
                break
        
        # Insert any remaining items
        for item in itemset[index:]:
            child_node = DPNode(item, labels.copy(), count, node)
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
    def __init__(self, item, labels, count=1, parent=None):
        self.item = item    
        self.count = count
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
    
    
    def insert_itemset(self, itemset):
        """ 
        Inserts a list of items into the tree.
        
        Parameters
        ----------
        itemset : list 
            Items that will be inserted into the tree.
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
            child_node = self.Node(item, node)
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
        def __init__(self, item, parent=None):
            self.item = item    
            self.parent = parent
            self.children = collections.defaultdict(MFITree.Node)
            
            if parent != None:
                parent.children[item] = self
