"""Admit a hash-pinned completed raw-span certificate for identical inputs."""

def admit(certificate,sources,input_rows):
 assert certificate['Passed'] and certificate['InputRows']==input_rows
 assert certificate['Sources']==sources,'Raw input content/order differs from the certified span'
 assert certificate['OriginalRowSubsetSpansEveryInputExactly']
 proof=certificate['ExactSpanProof'];assert proof['Passed'] and proof['AllInputRowsReplayed']
 chosen=certificate['SelectedInputIndices'];count=certificate['SelectedRows']
 assert proof['Rank']==count and len(chosen)==count and len(set(chosen))==count
 assert chosen==proof['NonzeroOriginalInputMinor']['InputRows']
 assert proof['NonzeroOriginalInputMinor']['Determinant']
 assert all(isinstance(i,int) and 0<=i<input_rows for i in chosen)
 return chosen
