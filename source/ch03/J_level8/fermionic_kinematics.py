"""Exact graded cyclicity and physical adjoints of SO(9)-singlet BFSS words at L<=8.

The nonstationary path uses independent scalar product moments. This module
assembles the kinematic rows only, using P_tilde=-iP on the source side.
"""
import gzip
import itertools
import json
from collections import Counter
from functools import lru_cache
from pathlib import Path

from exact_qsqrt2 import Q2, ONE, ZERO
from rebuild_bosonic_kinematics import pairings, moment, product

HERE = Path(__file__).resolve().parent
DEST = HERE / "graded-kinematics"


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


@lru_cache(None)
def field(a, b):
    return Q2(a, b)


def frozen(value):
    return tuple(map(frozen, value)) if isinstance(value, list) else value


def accumulate(row, key, value):
    if value:
        new = row.get(key, ZERO) + value
        if new:
            row[key] = new
        else:
            row.pop(key, None)


def plus(row, other, coefficient):
    for key, value in other.items():
        accumulate(row, key, coefficient*value)


def sparse(raw):
    return {j: field(*v) for j, v in enumerate(raw) if v != ["0", "0"]}


def times(left, right):
    result = []
    for row in left:
        new = {}
        for j, value in row.items():
            plus(new, right[j], value)
        result.append(new)
    return result


def eye(n):
    return [{i: ONE} for i in range(n)]


def inverse(matrix):
    n = len(matrix)
    augmented = [row | {i+n: ONE} for i, row in enumerate(matrix)]
    for j in range(n):
        i = next(i for i in range(j, n) if j in augmented[i])
        augmented[i], augmented[j] = augmented[j], augmented[i]
        scale = ONE / augmented[j][j]
        augmented[j] = {k: scale*v for k, v in augmented[j].items()}
        for i, row in enumerate(augmented):
            if i != j and j in row:
                plus(row, augmented[j], -row[j])
    result = [{k-n: v for k,v in row.items() if k >= n} for row in augmented]
    assert times(matrix, result) == eye(n)
    return result


def unpack(index, dims):
    coords = []
    for dim in reversed(dims):
        index, i = divmod(index, dim)
        coords.append(i)
    return tuple(reversed(coords))


metrics = read(HERE / "low-oracles/metrics.json")
metric = {k: [sparse(row) for row in v] for k,v in metrics.items()}


@lru_cache(None)
def components(name):
    data = read(HERE / "low-oracles" / (name + ".json"))
    values = {}
    for channel, entries in enumerate(data["channels"]):
        for key, value in entries:
            coords = unpack(key-1, data["dimensions"])
            values.setdefault(coords, {})[channel] = field(*value)
    return values


def select(rows, n):
    chosen, pivots = [], {}
    for coords, values in rows.items():
        row = dict(values)
        while row:
            first = min(row)
            if first not in pivots:
                factor = ONE / row[first]
                pivots[first] = {k: v*factor for k,v in row.items()}
                chosen.append(coords)
                break
            plus(row, pivots[first], -row[first])
        if len(chosen) == n:
            return chosen
    raise ArithmeticError("Component rank mismatch")


def dagger_point(name, coords):
    dual = []
    factor = ONE
    for kind, i in zip(name, coords):
        [(j, value)] = metric[kind*2][i].items()
        dual.append(j)
        factor *= value
    ns = name.count("s")
    return tuple(dual[:ns][::-1] + dual[ns:][::-1]), factor


@lru_cache(None)
def family(name):
    if "s" not in name:
        n = len(name)
        pairs = pairings(n)
        # Give each contracted pair a different vector weight and its dual.
        orbit = [(i,next(iter(row))) for i,row in enumerate(metric["vv"]) if i<next(iter(row))]
        coords = []
        for matching in pairs:
            point = [None]*n
            for (i,j),(x,y) in zip(matching,orbit):
                point[i],point[j] = x,y
            coords.append(tuple(point))
        def evaluate(c):
            return {i:v for i,p in enumerate(pairs)
                    if (v:=lower_component(("X",)*n,c).get(moment(("X",)*n,p)))}
        inv = inverse([evaluate(p) for p in coords])
        rotation = times(inv,[evaluate(p[1:]+p[:1]) for p in coords])
        dag_samples = []
        for p in coords:
            dc, factor = dagger_point(name,p)
            dag_samples.append({j:v*factor for j,v in evaluate(dc).items()})
        adj = times(inv,dag_samples)
        assert times(adj,adj)==eye(len(pairs))
        return coords,inv,{"V":rotation},adj
    path = HERE / "atlas" / (name + ".json")
    if path.exists():
        data = read(path)
        coords = [tuple(i-1 for i in point) for point in data["coordinate_selectors"]]
        inv = [sparse(row) for row in data["component_inverse_Qsqrt2"]]
        actions = [[sparse(row) for row in block] for block in data["generator_matrices_Qsqrt2"]]
    else:
        values = components(name)
        n = max(max(row) for row in values.values()) + 1
        coords = select(values, n)
        inv = inverse([values[c] for c in coords])
        actions = []
        for i in range(len(name)-1):
            if name[i] == name[i+1]:
                samples = [values.get(c[:i]+(c[i+1],c[i])+c[i+2:], {}) for c in coords]
                actions.append(times(inv, samples))
    n = len(coords)
    adj_path = HERE / "atlas" / (name+"-adjoint.json")
    if adj_path.exists():
        adj = [sparse(row) for row in read(adj_path)["action_Qsqrt2"]]
    else:
        values = components(name)
        samples = []
        for c in coords:
            dc, factor = dagger_point(name, c)
            samples.append({j: factor*v for j,v in values.get(dc, {}).items()})
        adj = times(inv, samples)
    assert times(adj, adj) == eye(n)
    ns = name.count("s")
    rotations = {}
    for kind, indices in (("S",range(max(0,ns-1))),("V",range(max(0,ns-1),len(actions)))):
        action = eye(n)
        for i in indices:
            action = times(action, actions[i])
        rotations[kind] = action
    return coords, inv, rotations, adj


def spin_first(word):
    return [i for i,k in enumerate(word) if k=="S"] + [i for i,k in enumerate(word) if k!="S"]


def kindname(word):
    n = word.count("S")
    return "s"*n + "v"*(len(word)-n)


def smoment(word, channel):
    if "S" not in word:
        return moment(word,pairings(len(word))[channel])
    return ("S", tuple(word), channel)


@lru_cache(None)
def lower_component(word, coords):
    if not word:
        return {None: ONE}
    ns = word.count("S")
    if ns % 2:
        return {}
    if ns:
        canonical = tuple(coords[i] for i in spin_first(word))
        return {smoment(word,j):v for j,v in components(kindname(word)).get(canonical,{}).items()}
    if len(word) % 2:
        return {}
    result = {}
    for pairs in pairings(len(word)):
        value = ONE
        for i,j in pairs:
            value *= metric["vv"][coords[i]].get(coords[j],ZERO)
        if value:
            result[moment(word,pairs)] = value
    return result


def corrections(word, point):
    coords = [None]*len(word)
    for i,value in zip(spin_first(word),point):
        coords[i] = value
    bracket = {("X","P"):1, ("P","X"):-1, ("S","S"):1}
    result = {}
    for j in range(1,len(word)):
        sign = bracket.get((word[0],word[j]),0)
        if not sign:
            continue
        kind = "ss" if word[0]=="S" else "vv"
        g = metric[kind][coords[0]].get(coords[j])
        if not g:
            continue
        left, right = word[1:j], word[j+1:]
        if word[0]=="S" and left.count("S") % 2:
            sign *= -1
        # Odd-spinor and odd purely vector lower correlators vanish by SO(9).
        left_values = lower_component(left,tuple(coords[1:j]))
        if not left_values:
            continue
        right_values = lower_component(right,tuple(coords[j+1:]))
        for l, lv in left_values.items():
            for r, rv in right_values.items():
                accumulate(result, product(l,r), sign*g*lv*rv)
    return result


def assemble(high_words=()):
    with gzip.open(HERE / "bosonic-kinematics/exact-source.json.gz","rt") as fin:
        bosonic = json.load(fin)
    labels = [frozen(label) for label in bosonic["labels"]]
    where = {label:i for i,label in enumerate(labels)}
    rows = [({j:field(*v) for j,v in row["entries"]},field(*row["constant"]),row["tag"]) for row in bosonic["rows"]]

    def emit(terms, part, tag):
        entries = {}
        for label,v in terms.items():
            if label is not None and v:
                key = (label,part)
                if key not in where:
                    where[key] = len(labels)
                    labels.append(key)
                entries[where[key]] = v
        c = terms.get(None,ZERO) if part=="Re" else ZERO
        if entries or c:
            rows.append((entries,c,tag))

    counts = Counter()
    for batch in [itertools.chain.from_iterable(itertools.product("XPS",repeat=l) for l in range(2,8)),
                  high_words]:
        lofty = batch is high_words
        for word in batch:
            if not lofty and (word.count("S") not in (2,4) or 2*word.count("X")+4*word.count("P")+3*word.count("S") > 16):
                continue
            name = kindname(word)
            points, inv, rotations, adj = family(name)
            counts[name] += 1
            correction = times(inv, [corrections(word,p) for p in points])
            rot = word[1:]+word[:1]
            graded = -1 if word[0]=="S" else 1
            parity = (-1)**word.count("P")
            action = rotations["S" if word[0]=="S" else "V"]
            for i in range(len(points)):
                cyc = {smoment(word,i):ONE}
                for j,v in action[i].items():
                    accumulate(cyc, smoment(rot,j), -graded*v)
                plus(cyc, correction[i], -ONE)
                for part,conj in (("Re",1),("Im",-1)):
                    key = (smoment(word,i),part)
                    if key not in where:
                        where[key] = len(labels)
                        labels.append(key)
                    emit(cyc,part,"graded-cyclicity")
                    herm = {smoment(word,i):ONE}
                    for j,v in adj[i].items():
                        accumulate(herm, smoment(word[::-1],j), -conj*parity*v)
                    emit(herm,part,"weight-basis-adjoint")
    xx = moment(("X","X"),((0,1),))
    ss = smoment(("S","S"),0)
    lifted = product(xx,ss)
    mixed_lifts = {label for label,_ in labels if label[0]=="T" and any(m[0]=="S" for m in label[1:])}
    if not high_words:
        assert mixed_lifts == {lifted}, mixed_lifts
    assert read(HERE/"low-oracles/ss.json")["legacy_channel_factors"] == ["1"]
    for part in ("Re","Im"):
        emit({lifted:Q2(2), xx:-ONE},part,"lifted-Clifford")
    return labels,rows,counts


def main():
    labels,rows,counts = assemble()
    DEST.mkdir(exist_ok=True)
    temp = DEST / "exact-source.tmp.gz"
    with gzip.open(temp,"wt") as out:
        json.dump({"labels":labels, "rows":[[sorted((j,v.pair()) for j,v in row.items()), c.pair(), tag]
                  for row,c,tag in rows], "fermionic_word_counts":counts},out,separators=(",",":"))
    temp.replace(DEST / "exact-source.json.gz")
    print("GRADED_SOURCE",len(labels),len(rows),dict(counts),flush=True)


if __name__=="__main__":
    main()
