"""Convert the GP text export an.txt (48 lines of Vecsmall([...]) ) to an.npy (int32) in the scratchpad."""
import numpy as np
SP = "C:/Users/BanyAI/AppData/Local/Temp/claude/s/780902897901/scratchpad/"
parts = [np.array(l[l.index('[') + 1:l.rindex(']')].split(','), dtype=np.int32) for l in open(SP + "an.txt")]
a = np.concatenate(parts)
assert len(a) == 48_000_000 and a[:5].tolist() == [1, -1, -3, 1, -4]
np.save(SP + "an.npy", a)
print(len(a))
