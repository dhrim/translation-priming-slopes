"""Numpy re-implementation of the Multilink v2.2.0 dynamics."""
from __future__ import annotations
import csv, json, math
from dataclasses import dataclass, field
import numpy as np
import scipy.sparse as sp

I_T, O_T, P_T, S_T, L_T = 0, 1, 2, 3, 4


def levenshtein(s: str, t: str) -> int:
    n, m = len(s), len(t)
    if n == 0: return m
    if m == 0: return n
    prev = list(range(m + 1))
    for i in range(1, n + 1):
        cur = [i] + [0] * m
        si = s[i - 1]
        for j in range(1, m + 1):
            cost = 0 if si == t[j - 1] else 1
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + cost)
        prev = cur
    return prev[m]


def rla_function(opm: float) -> float:
    if opm <= 0: return -math.inf
    return -math.exp(-(1.0 / 7.0) * math.log(1000.0 * opm))


MIN_ACT_RLA = rla_function(0.01)


@dataclass
class Params:
    MIN_ACT: float = -0.2
    MAX_ACT: float = 1.0
    DECAY_RATE: float = 0.07
    MIN_REST: float = -0.2
    MAX_REST: float = 0.0
    MAX_OPB: float = 0.6402259325203161
    IO_multiplier: float = 0.2
    SS_multiplier: float = 0.0
    criterion_value: float = 0.72
    I_rest: float = 1.0
    L_rest: float = -0.2
    conn: dict = field(default_factory=dict)
    pools: dict = field(default_factory=dict)

    @staticmethod
    def from_json(path: str) -> "Params":
        d = json.load(open(path, encoding="utf-8"))
        p = Params()
        for k in ["MIN_ACT", "MAX_ACT", "DECAY_RATE", "MIN_REST", "MAX_REST", "MAX_OPB", "IO_multiplier", "SS_multiplier",
                  "criterion_value", "I_rest", "L_rest"]:
            if k in d: setattr(p, k, float(d[k]))
        p.conn = {k: float(v) for k, v in d["connectionParameters"].items()}
        p.pools = d["poolConfigurations"]
        return p

    def w(self, name: str) -> float:
        return self.conn.get(name, 0.0)

    def rest_by_type(self, rla: float, ntype: int) -> float:
        if ntype in (O_T, P_T):
            return self.MIN_REST + rla * (abs(self.MIN_REST) / self.MAX_OPB)
        if ntype == S_T:
            return self.MIN_REST
        raise ValueError


def pool_type(pool_name: str) -> int:
    kind = pool_name.split(":")[-1]
    return {"O": O_T, "P": P_T}[kind]


def pool_language(pool_name: str) -> str:
    return pool_name.split(":")[0]


class Network:

    def __init__(self, params: Params):
        self.p = params
        self.symbols: list[str] = []
        self.ntype: list[int] = []
        self.pool: list[str] = []
        self.rest: list[float] = []
        self.edges: list[tuple[int, int, float, float, str]] = []
        self.concepts: list[dict] = []
        self._lookup: dict[tuple[str, str, float], int] = {}

    def add_node(self, symbol: str, ntype: int, pool: str, rest: float) -> int:
        idx = len(self.symbols)
        self.symbols.append(symbol); self.ntype.append(ntype); self.pool.append(pool); self.rest.append(rest)
        return idx

    def add_edge(self, fr: int, to: int, w_fwd: float, w_bck: float, fwd_type: str):
        self.edges.append((fr, to, w_fwd, w_bck, fwd_type))

    def build_from_lexicon(self, lexicon_csv: str, comment_mark: str = "//"):
        p = self.p
        self.input_node = self.add_node("INode", I_T, "INode", p.I_rest)
        langs = sorted({pool_language(n) for n in p.pools})
        self.lang_node = {lg: self.add_node(lg, L_T, "LNodes", p.L_rest) for lg in langs}
        with open(lexicon_csv, encoding="utf-8-sig", newline="") as f:
            rows = list(csv.DictReader(f))
        first_col = list(rows[0].keys())[0]
        self.o_nodes_by_lang: dict[str, list[int]] = {lg: [] for lg in langs}
        for row in rows:
            if row[first_col].startswith(comment_mark):
                continue
            reps = {}
            for pool_name, cfg in p.pools.items():
                sym = row[cfg["symbols"]].strip()
                if not sym: continue
                freq = float(row[cfg["frequencies"]]) * float(cfg["multiplier"])
                reps[pool_name] = (sym, freq)
            if not reps: continue
            rlas = {pn: rla_function(fr) - MIN_ACT_RLA for pn, (sym, fr) in reps.items()}
            s_rest = p.rest_by_type(max(rlas.values()), S_T)
            s_sym = "/".join(sym for sym, _ in reps.values())
            s_idx = self.add_node(s_sym, S_T, "SNodes", s_rest)
            concept = {"S": s_idx}
            for pool_name, (sym, fr) in reps.items():
                nt = pool_type(pool_name)
                rest = p.rest_by_type(rlas[pool_name], nt)
                if math.isinf(rest):
                    continue
                key = (pool_name, sym.upper(), round(rest, 12))
                if key in self._lookup:
                    idx = self._lookup[key]; polysemic = True
                else:
                    idx = self.add_node(sym, nt, pool_name, rest); self._lookup[key] = idx; polysemic = False
                    if nt == O_T: self.o_nodes_by_lang[pool_language(pool_name)].append(idx)
                concept[pool_name] = idx
                if polysemic:
                    continue
                lg = pool_language(pool_name)
                if nt == O_T:
                    self.add_edge(idx, s_idx, p.w("OS_alpha"), p.w("SO_alpha"), "OS_alpha")
                    self.add_edge(self.input_node, idx, 0.0, 0.0, "IO_alpha")
                else:
                    self.add_edge(idx, s_idx, p.w("PS_alpha"), p.w("SP_alpha"), "PS_alpha")
                    o_idx = concept.get(f"{lg}:O")
                    if o_idx is not None:
                        self.add_edge(o_idx, idx, p.w("OP_alpha"), p.w("PO_alpha"), "OP_alpha")
                for lg2, l_idx in self.lang_node.items():
                    if lg2 == lg:
                        a, b = ("OL_alpha", "LO_alpha") if nt == O_T else ("PL_alpha", "LP_alpha")
                    else:
                        a, b = ("OL_gamma", "LO_gamma") if nt == O_T else ("PL_gamma", "LP_gamma")
                    self.add_edge(idx, l_idx, p.w(a), p.w(b), a)
            self.concepts.append(concept)
        self.finalize()

    def finalize(self):
        n = len(self.symbols)
        self.n = n
        self.rest_arr = np.array(self.rest, dtype=float)
        self.ntype_arr = np.array(self.ntype, dtype=int)
        rows, cols, vals = [], [], []
        os_rows, os_cols, os_vals = [], [], []
        self.io_edge_targets = []
        for fr, to, wf, wb, t in self.edges:
            if t == "IO_alpha":
                self.io_edge_targets.append(to); continue
            if t == "OS_alpha":
                if wf != 0.0: os_rows.append(to); os_cols.append(fr); os_vals.append(wf)
                if wb != 0.0: rows.append(fr); cols.append(to); vals.append(wb)
                continue
            if wf != 0.0: rows.append(to); cols.append(fr); vals.append(wf)
            if wb != 0.0: rows.append(fr); cols.append(to); vals.append(wb)
        self.W = sp.csr_matrix((vals, (rows, cols)), shape=(n, n))
        self.W_os = sp.csr_matrix((os_vals, (os_rows, os_cols)), shape=(n, n))
        self.io_targets = np.array(sorted(set(self.io_edge_targets)), dtype=int)
        self.io_symbols = [self.symbols[i] for i in self.io_targets]
        self._sym_key = hash(tuple(self.io_symbols))
        self.gamma = np.zeros(5)
        self.gamma[O_T] = self.p.w("OO_gamma"); self.gamma[P_T] = self.p.w("PP_gamma")
        self.gamma[S_T] = self.p.w("SS_gamma"); self.gamma[L_T] = self.p.w("LL_gamma")
        self.type_masks = {t: (self.ntype_arr == t) for t in (O_T, P_T, S_T, L_T)}
        self._io_cache: dict[str, np.ndarray] = {}

    _score_cache: dict[tuple, np.ndarray] = {}

    def io_weights(self, word: str) -> np.ndarray:
        if word in self._io_cache: return self._io_cache[word]
        w = np.zeros(self.n)
        if word:
            key = (word, self._sym_key)
            s3 = Network._score_cache.get(key)
            if s3 is None:
                s3 = np.zeros(len(self.io_symbols))
                for j, sym in enumerate(self.io_symbols):
                    dist = levenshtein(word, sym); max_l = max(len(word), len(sym))
                    score = (max_l - dist) / max_l
                    if score > 0.0: s3[j] = score ** 3
                Network._score_cache[key] = s3
            w[self.io_targets] = self.p.IO_multiplier * s3
        self._io_cache[word] = w
        return w

    def run(self, inputs: list[str | None], n_cycles: int) -> np.ndarray:
        p = self.p
        act = self.rest_arr.copy()
        hist = np.empty((self.n, n_cycles + 1)); hist[:, 0] = act
        act[self.input_node] = p.I_rest
        active = np.zeros(self.n, dtype=bool); active[self.input_node] = True
        io_w = np.zeros(self.n)
        os_rule = self.W_os.getnnz() > 0
        W_os_csr = self.W_os.tocsr() if os_rule else None
        for c in range(n_cycles):
            if c < len(inputs) and inputs[c] is not None:
                io_w = self.io_weights(inputs[c])
            a_act = np.where(active, act, 0.0)
            a_pos = np.where(a_act > 0, a_act, 0.0)
            net = self.W @ a_pos
            net += io_w * (act[self.input_node] if act[self.input_node] > 0 else 0.0)
            if os_rule:
                contrib = W_os_csr.multiply(a_pos[np.newaxis, :]).tocsr()
                tot = np.asarray(contrib.sum(axis=1)).ravel()
                mx = contrib.max(axis=1).toarray().ravel()
                net += tot - 0.5 * (tot - mx)
            for t, g in ((O_T, self.gamma[O_T]), (P_T, self.gamma[P_T]), (S_T, self.gamma[S_T]), (L_T, self.gamma[L_T])):
                if g == 0.0: continue
                m = self.type_masks[t]
                s = float(a_pos[m].sum())
                net[m] += g * (s - a_pos[m])
            net[self.input_node] = 0.0
            effect = np.where(net > 0, net * (p.MAX_ACT - act), np.where(net < 0, net * (act - p.MIN_ACT), 0.0))
            new = act - p.DECAY_RATE * (act - self.rest_arr) + effect
            new = np.clip(new, p.MIN_ACT, p.MAX_ACT)
            new[self.input_node] = act[self.input_node]
            active = active | ((new > 0.0) & (act < 0.0))
            active = active & ~((act >= 0.0) & (new < 0.0))
            active[self.input_node] = True
            act = new
            hist[:, c + 1] = act
        return hist

    def threshold_response(self, hist: np.ndarray, pool_names: list[str]) -> tuple[str, float]:
        thr = self.p.criterion_value
        best, best_sym = None, None
        pool_arr = np.array(self.pool)
        for pn in pool_names:
            for idx in np.where((pool_arr == pn) & (self.ntype_arr == O_T))[0]:
                h = hist[idx]
                above = np.where(h[1:] >= thr)[0]
                if above.size == 0: continue
                i = int(above[0]) + 1
                a = (h[i] - h[i - 1]) / 1.0; b = h[i - 1] - a * (i - 1)
                interp = (thr - b) / a
                if best is None or interp < best:
                    best, best_sym = interp, self.symbols[idx]
        if best is None: return "NO", 0.0
        return "YES", float(best)


def parse_input_line(line: str, n_cycles: int) -> list[str | None]:
    """'0:HUIS,2:HOUSE' → [HUIS, None, HOUSE, None, ...]"""
    arr: list[str | None] = [None] * n_cycles
    for tok in line.replace(" ", "").split(","):
        c, w = tok.split(":"); arr[int(c)] = w
    return arr


if __name__ == "__main__":
    import sys, time
    ex = sys.argv[1]
    p = Params.from_json(f"{ex}/parameters.json")
    net = Network(p)
    t0 = time.time(); net.build_from_lexicon(f"{ex}/Balanced_lexicon_plus_cognates_1534_word_pairs_2022-02-02.csv")
    print(f"built {net.n} nodes, {net.W.getnnz()} plain edges, {net.W_os.getnnz()} OS edges in {time.time()-t0:.2f}s")
    for line in ["0:HOUSE", "0:HUIS,2:HOUSE", "0:TAFEL,2:HOUSE", "0:HUIS,2:#####,3:HOUSE"]:
        t0 = time.time(); h = net.run(parse_input_line(line, 40), 40)
        print(line, net.threshold_response(h, ["English:O"]), f"{(time.time()-t0)*1000:.1f} ms")
