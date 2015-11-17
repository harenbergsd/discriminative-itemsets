import unittest
import dptools as dp

class TestDiscrim(unittest.TestCase):
    def test_discrim_01(self):
        databases = []
        databases.append([[1,2,3,4],[1,2,5],[1,2,6],[4,6],[3,4]])
        databases.append([[1,2,3,5],[1,4,6],[1,2,6],[3,4]])
        databases.append([[1,2,5],[1,4,7],[1,2,6],[3,4]])
        databases.append([[3,4]])
        
        mdis = dp.maximal_discrim_itemsets(databases, minsup=0, pclass=[0,1], dthresh=3, nclasses=[[2,3]])
        mdis = sorted([tuple(sorted(mdi)) for mdi in mdis])
        expected = sorted([(1,2,3,4), (1,2,3,5), (1,4,6)])
        self.assertEqual(mdis, expected)
    
        mdis = dp.maximal_discrim_itemsets(databases, minsup=1, pclass=[0,1], dthresh=4, nclasses=[[2,3]])
        mdis = sorted([tuple(sorted(mdi)) for mdi in mdis])
        expected = sorted([(1,2,3),(4,6)])
        self.assertEqual(mdis, expected)
        
        mdis = dp.maximal_discrim_itemsets(databases, minsup=0, pclass=[0,1], dthresh=1, nclasses=[[2,3]])
        mdis = sorted([tuple(sorted(mdi)) for mdi in mdis])
        expected = sorted([(1,2,3,4),(1,2,3,5),(1,2,6),(1,4,6)])
        self.assertEqual(mdis, expected)
        
        mdis = dp.maximal_discrim_itemsets(databases, minsup=1, pclass=[0,1], dthresh=0, nclasses=[[2,3]])
        mdis = sorted([tuple(sorted(mdi)) for mdi in mdis])
        expected = sorted([(1,2,3),(1,2,6),(4,6),(3,4),(1,4),(1,2,5)])
        self.assertEqual(mdis, expected)
    

    def test_discrim_02(self):
        databases = []
        databases.append([[1]])
        databases.append([[1,2]])
        databases.append([[1,2,3]])
        databases.append([[1,2,3,4]])
        
        mdis = dp.maximal_discrim_itemsets(databases, minsup=0, pclass=[0,1], dthresh=1, nclasses=[[2,3]])
        mdis = sorted([tuple(sorted(mdi)) for mdi in mdis])
        expected = [(1,)]
        self.assertEqual(mdis, expected)
        
        mdis = dp.maximal_discrim_itemsets(databases, minsup=0, pclass=[2,3], dthresh=3, nclasses=[[0,1]])
        mdis = sorted([tuple(sorted(mdi)) for mdi in mdis])
        expected = [(1,2,3,4)]
        self.assertEqual(mdis, expected)
        
        mdis = dp.maximal_discrim_itemsets(databases, minsup=0, pclass=[1,2], dthresh=2, nclasses=[[0,3]])
        mdis = sorted([tuple(sorted(mdi)) for mdi in mdis])
        expected = [(1,2)]
        self.assertEqual(mdis, expected)




class TestFPENode(unittest.TestCase):
    def test_itempath_to_root(self):
        node4 = self.tree.nodes[4][0]
        self.assertEqual(node4.itempath_to_root(reverse=True), [1,2,3])
        node6 = self.tree.nodes[6][0]
        self.assertEqual(node6.itempath_to_root(reverse=True), [1,5])


    def setUp(self):
        self.tree = dp.DPTree(5)
        self.tree.insert_itemset([1,2,3,4],[0])
        self.tree.insert_itemset([1,5,6],[1])




if __name__ == '__main__':
    unittest.main()
