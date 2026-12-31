"""Testbed with a distributed semantic layer and the implementations of the translation priming asymmetry.

Implementations (--cell): N    no deficit
                          B-B  B, lower resting activation of L2 words
                          B-R  B with a lower activation floor of L2 words
                          B-I  B with a lower input gain of L2 words
                          S-B  S, weaker connections between L2 words and semantic features"""
from __future__ import annotations
import copy, csv, math
import numpy as np
from multilink_np import Network, Params, rla_function, MIN_ACT_RLA, O_T, S_T, L_T, I_T, levenshtein, pool_type, pool_language

L1, L2 = "Dutch", "English"
CELLS = ["N", "B-B", "S-B", "B-R", "B-I"]


class Mech:
    """Deficit of one participant: delta (resting activation), w (semantic connection), gain (input), floor (activation floor)."""
    def __init__(self, delta=0.0, w=1.0, gain=1.0, floor=None):
        self.delta, self.w, self.gain, self.floor = float(delta), float(w), float(gain), floor

    def as_dict(self): return {"delta": self.delta, "w": self.w, "gain": self.gain}


def G_of(z: float, beta: float, mapping: str) -> float:
    if mapping == "sigmoid": return 2.0 / (1.0 + math.exp(beta * z))
    if mapping == "exp": return math.exp(-beta * z)
    if mapping == "linear": return max(0.0, 1.0 - beta * z)
    raise ValueError(mapping)


def mech_from_z(cell: str, z: float, delta0: float, w0: float, beta: float, mapping: str, floor: float) -> Mech:
    G = G_of(z, beta, mapping)
    if cell == "N": return Mech()
    if cell == "B-B": return Mech(delta=max(0.0, delta0 * G))
    if cell == "B-R": return Mech(delta=max(0.0, delta0 * G), floor=floor)
    if cell == "B-I": return Mech(gain=min(1.0, max(0.05, 1.0 - delta0 * G)))
    if cell == "S-B": return Mech(w=min(1.0, max(0.05, 1.0 - (1.0 - w0) * G)))
    raise ValueError(cell)


class Testbed(Network):
    def __init__(self, params: Params, k: int = 8, mech: Mech | None = None, polysemy: str = "dup"):
        self.mech = mech or Mech(); self._floor0 = float(params.MIN_ACT)
        if self.mech.floor is not None:
            params = copy.copy(params); params.MIN_ACT = self.mech.floor
        super().__init__(params)
        self.k = int(k); self.polysemy = polysemy; self._io_gain = {}

    def build_from_lexicon(self, lexicon_csv: str, comment_mark: str = "//"):
        p, m, k = self.p, self.mech, self.k
        self.input_node = self.add_node("INode", I_T, "INode", p.I_rest)
        langs = sorted({pool_language(n) for n in p.pools})
        self.lang_node = {lg: self.add_node(lg, L_T, "LNodes", p.L_rest) for lg in langs}
        with open(lexicon_csv, encoding="utf-8-sig", newline="") as fh:
            rows = list(csv.DictReader(fh))
        first_col = list(rows[0].keys())[0]
        self.o_nodes_by_lang = {lg: [] for lg in langs}
        fb_os, fb_ps = p.w("SO_alpha"), p.w("SP_alpha")
        for row in rows:
            if row[first_col].startswith(comment_mark): continue
            reps = {}
            for pool_name, cfg in p.pools.items():
                sym = row[cfg["symbols"]].strip()
                if sym: reps[pool_name] = (sym, float(row[cfg["frequencies"]]))
            if not reps: continue
            feats = [self.add_node(f"F{len(self.concepts)}_{j}", S_T, "SNodes", p.rest_by_type(0.0, S_T)) for j in range(k)]
            concept = {"F": feats}
            for pool_name, (sym, fr) in reps.items():
                nt = pool_type(pool_name); lg = pool_language(pool_name)
                rest = p.rest_by_type(rla_function(fr) - MIN_ACT_RLA, nt)
                if math.isinf(rest): continue
                is_l2 = (lg == L2)
                if nt == O_T and is_l2: rest -= m.delta
                rest = max(rest, p.MIN_ACT)
                key = (pool_name, sym.upper(), round(rest, 12))
                if self.polysemy == "reuse" and key in self._lookup:
                    concept[pool_name] = self._lookup[key]; continue
                idx = self.add_node(sym, nt, pool_name, rest); self._lookup[key] = idx
                if nt == O_T: self.o_nodes_by_lang[lg].append(idx)
                concept[pool_name] = idx
                wmul = m.w if is_l2 else 1.0
                if nt == O_T:
                    for fidx in feats:
                        self.add_edge(idx, fidx, p.w("OS_alpha") * wmul, fb_os * wmul / len(feats), "OS_alpha")
                    self.add_edge(self.input_node, idx, 0.0, 0.0, "IO_alpha")
                else:
                    for fidx in feats:
                        self.add_edge(idx, fidx, p.w("PS_alpha") * wmul, fb_ps * wmul / len(feats), "PS_alpha")
                    o_idx = concept.get(f"{lg}:O")
                    if o_idx is not None:
                        self.add_edge(o_idx, idx, p.w("OP_alpha"), p.w("PO_alpha"), "OP_alpha")
                for lg2, l_idx in self.lang_node.items():
                    if lg2 == lg: a, b = ("OL_alpha", "LO_alpha") if nt == O_T else ("PL_alpha", "LP_alpha")
                    else:         a, b = ("OL_gamma", "LO_gamma") if nt == O_T else ("PL_gamma", "LP_gamma")
                    self.add_edge(idx, l_idx, p.w(a), p.w(b), a)
            self.concepts.append(concept)
        self.finalize()
        self.gamma[S_T] = self.p.w("SS_gamma") / k

    def finalize(self):
        super().finalize()
        self._l2o = np.zeros(self.n, dtype=bool); self._l2o[self.o_nodes_by_lang.get(L2, [])] = True
        if self.mech.floor is not None: self.p.MIN_ACT = np.where(self._l2o, self.mech.floor, self._floor0)

    def io_weights(self, word):
        if self.mech.gain == 1.0: return super().io_weights(word)
        if word not in self._io_gain:
            w = super().io_weights(word).copy(); w[self._l2o] *= self.mech.gain; self._io_gain[word] = w
        return self._io_gain[word]

    def pairs(self) -> list[dict]:
        out = []
        for c in self.concepts:
            o1, o2 = c.get(f"{L1}:O"), c.get(f"{L2}:O")
            if o1 is None or o2 is None: continue
            s1, s2 = self.symbols[o1], self.symbols[o2]
            ml = max(len(s1), len(s2)); score = (ml - levenshtein(s1, s2)) / ml
            out.append({"l1": s1, "l2": s2, "score": score})
        return out
