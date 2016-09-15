import dptools as dp

data_1 = [ [1,2,3], [2,4] ]
data_2 = [ [1,2], [5] ]
data_3 = [ [1,2,5], [5] ]
data_4 = [ [2,4,5], [1,4] ]

dataset = [data_1, data_2, data_3, data_4]

min_support = 0.75
frequent_sets = dp.max_persistent(min_support, dataset)

class_1 = [0, 3]
class_2 = [1, 2]
discriminative_sets = dp.discriminative(class_1, class_2, dataset)

dp.write_itemsets(frequent_sets, "frequent.txt")
dp.write_itemsets(discriminative_sets, "discriminative.txt")
