"""Keep every reusable action on one node and preserve all planned channels."""
import os,sys,unittest
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parent))
with patch.dict(os.environ,WARD_DATA_ROOT='unused-test-root',WARD_OUTPUT_ROOT='unused-test-output'):
    from .high_ward_general_batch import shard_tasks


class GeneralPartitionTests(unittest.TestCase):
    def plan(self):
        channels=[]
        for color in [[0,0],[1,1],[3,0]]:
            for li in range(3):
                for ri in range(2):
                    channels.append(dict(LeftColor=color,LeftSpin=[1,0,0,0],RightSpin=[0,0,0,1],
                        LeftSector=str(color)+'-a'+str(li),RightSector=str(color)+'-b'+str(ri),SourceRows=li+ri+1))
        return dict(Stages=[dict(Stage='A-existing-Gram',Grade=[6,0,1],Channels=channels),
                           dict(Stage='B-boundary-action',Grade=[8,0,1],Channels=channels)])

    def test_partition_has_no_lost_or_duplicated_pair(self):
        buckets,costs=shard_tasks(self.plan(),4)
        pairs=[(t['LeftSector'],t['RightSector']) for b in buckets for t in b]
        self.assertEqual(len(pairs),18)
        self.assertEqual(len(set(pairs)),18)
        self.assertEqual(shard_tasks(self.plan(),4),(buckets,costs))

    def test_shared_left_and_right_actions_stay_on_the_same_node(self):
        buckets,_=shard_tasks(self.plan(),4);locations={}
        for node,bucket in enumerate(buckets):
            for task in bucket:
                for key in [('left',task['LeftSector'],tuple(task['RightSpin'])),
                            ('right',task['RightSector'],tuple(task['LeftSpin']))]:
                    self.assertEqual(locations.setdefault(key,node),node)

    def test_boundary_selection_preserves_every_top_order_pair(self):
        buckets,_=shard_tasks(self.plan(),4,stage='B-boundary-action')
        tasks=[t for bucket in buckets for t in bucket]
        self.assertEqual(len(tasks),18)
        self.assertTrue(all(t['SourceGrade']==[8,0,1] for t in tasks))
        self.assertEqual(len({t['Tag'] for t in tasks}),18)
