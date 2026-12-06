// Kociemba two-phase solver, written from the published algorithm.
// Coordinates are ranked with combinadics + Lehmer codes; every move and
// pruning table is generated at run time (nothing shipped), and the search
// is budgeted by node count only, never by the clock, so two runs agree
// byte for byte.
//
// Phase 1 reaches the subgroup H = <U, D, R2, F2, L2, B2> (oriented cube,
// slice edges in the middle layer). Phase 2 solves inside H.
// Phase-1 pruning: max(slice+flip, slice+twist, twist+flip). Phase-2
// pruning: max(slice+URtoDF+parity, slice+URFtoDLF+parity).
//
// Wall-time safety: the whole run is bounded by fixed node budgets, and
// the fallback search that runs when a cube finds no solution is bounded
// too, so a hard cube can never blow the 60 s wall by searching on.

import { Cube, BASIC } from './cube.mjs';

// ---------------------------------------------------------------- combinatorics

const CNK = [];
for (let n = 0; n <= 12; n++) {
  CNK[n] = [];
  for (let k = 0; k <= 12; k++) CNK[n][k] = 0;
  CNK[n][0] = 1;
  for (let k = 1; k <= n; k++) CNK[n][k] = CNK[n - 1][k - 1] + CNK[n - 1][k];
}
const FACT = [1, 1, 2, 6, 24, 120, 720, 5040];

// Rank of k ascending positions among n (combinadic).
function combRank(pos) {
  let r = 0;
  for (let i = 0; i < pos.length; i++) r += CNK[pos[i]][i + 1];
  return r;
}
// Inverse: fills out (length k) with the ascending positions of rank r.
function combUnrank(r, k, n, out) {
  for (let i = k - 1; i >= 0; i--) {
    const hi = i === k - 1 ? n - 1 : out[i + 1] - 1;
    let p = i;
    while (p + 1 <= hi && CNK[p + 1][i + 1] <= r) p++;
    out[i] = p;
    r -= CNK[p][i + 1];
  }
  return out;
}
// Lehmer rank of seq (a permutation of sorted, both length k).
function permRank(seq, sorted) {
  const used = new Array(sorted.length).fill(false);
  let r = 0;
  for (let i = 0; i < seq.length; i++) {
    let c = 0;
    for (let j = 0; j < sorted.length; j++) {
      if (sorted[j] === seq[i]) break;
      if (!used[j]) c++;
    }
    for (let j = 0; j < sorted.length; j++) if (sorted[j] === seq[i]) used[j] = true;
    r = r * (seq.length - i) + c;
  }
  return r;
}
// Inverse Lehmer: fills out with the permutation of sorted of rank r.
function permUnrank(r, k, sorted, out) {
  const rest = sorted.slice();
  for (let i = 0; i < k; i++) {
    const f = FACT[k - 1 - i];
    const idx = (r / f) | 0;
    r -= idx * f;
    out[i] = rest[idx];
    rest.splice(idx, 1);
  }
  return out;
}

// Positions of the given piece ids inside arr (scanning slots ascending).
function positionsOf(arr, lo, hi, out) {
  let n = 0;
  for (let j = 0; j < arr.length; j++) if (arr[j] >= lo && arr[j] <= hi) out[n++] = j;
  return n;
}

// ---------------------------------------------------------------- coordinates
// Each coordinate has get(cube) and set(cube, index); set resets the cube
// to solved first, then places the tracked pieces.

const _pos = new Array(12);
const _ord = new Array(12);

function twistGet(c) {
  let v = 0;
  for (let i = 0; i < 7; i++) v = 3 * v + c.co[i];
  return v;
}
function twistSet(c, idx) {
  c.cp = [0, 1, 2, 3, 4, 5, 6, 7]; c.co = [0, 0, 0, 0, 0, 0, 0, 0];
  c.ep = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]; c.eo = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];
  let s = 0;
  for (let i = 6; i >= 0; i--) { c.co[i] = idx % 3; s += c.co[i]; idx = (idx / 3) | 0; }
  c.co[7] = (3 - (s % 3)) % 3;
}
function flipGet(c) {
  let v = 0;
  for (let i = 0; i < 11; i++) v = 2 * v + c.eo[i];
  return v;
}
function flipSet(c, idx) {
  c.cp = [0, 1, 2, 3, 4, 5, 6, 7]; c.co = [0, 0, 0, 0, 0, 0, 0, 0];
  c.ep = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]; c.eo = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];
  let s = 0;
  for (let i = 10; i >= 0; i--) { c.eo[i] = idx % 2; s += c.eo[i]; idx = (idx / 2) | 0; }
  c.eo[11] = (2 - (s % 2)) % 2;
}
// Rank of k ascending positions among n, counted from the far end, so the
// LAST k positions rank 0 (the slice edges sit in the last slots when solved).
function combRankRev(pos, n) {
  const k = pos.length;
  let r = 0;
  for (let i = 0; i < k; i++) r += CNK[n - 1 - pos[k - 1 - i]][i + 1];
  return r;
}
// Inverse of combRankRev.
function combUnrankRev(r, k, n, out) {
  const q = combUnrank(r, k, n, new Array(k));
  for (let i = 0; i < k; i++) out[i] = n - 1 - q[k - 1 - i];
  return out;
}
// FRtoBR: which 4 of the 12 slots hold the slice edges (8..11), times the
// order they sit in. Index = comb(12,4) * 24 + perm; the solved cube is 0
// (slice edges in the last four slots, in order).
function frtobrGet(c) {
  positionsOf(c.ep, 8, 11, _pos);
  for (let t = 0; t < 4; t++) _ord[t] = c.ep[_pos[t]];
  return combRankRev(_pos.slice(0, 4), 12) * 24 + permRank(_ord.slice(0, 4), [8, 9, 10, 11]);
}
function frtobrSet(c, idx) {
  c.cp = [0, 1, 2, 3, 4, 5, 6, 7]; c.co = [0, 0, 0, 0, 0, 0, 0, 0];
  c.ep = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]; c.eo = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];
  const pos = combUnrankRev((idx / 24) | 0, 4, 12, new Array(4));
  const ord = permUnrank(idx % 24, 4, [8, 9, 10, 11], new Array(4));
  const rest = [0, 1, 2, 3, 4, 5, 6, 7];
  let ri = 0;
  const inPos = new Set(pos);
  for (let j = 0; j < 12; j++) {
    if (inPos.has(j)) c.ep[j] = ord[pos.indexOf(j)];
    else c.ep[j] = rest[ri++];
  }
}
// URFtoDLF: which 6 of the 8 corner slots hold corners 0..5, times order.
function urftodlfGet(c) {
  positionsOf(c.cp, 0, 5, _pos);
  for (let t = 0; t < 6; t++) _ord[t] = c.cp[_pos[t]];
  return combRank(_pos.slice(0, 6)) * 720 + permRank(_ord.slice(0, 6), [0, 1, 2, 3, 4, 5]);
}
function urftodlfSet(c, idx) {
  c.cp = [0, 1, 2, 3, 4, 5, 6, 7]; c.co = [0, 0, 0, 0, 0, 0, 0, 0];
  c.ep = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]; c.eo = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];
  const pos = combUnrank((idx / 720) | 0, 6, 8, new Array(6));
  const ord = permUnrank(idx % 720, 6, [0, 1, 2, 3, 4, 5], new Array(6));
  const rest = [6, 7];
  let ri = 0;
  const inPos = new Set(pos);
  for (let j = 0; j < 8; j++) {
    if (inPos.has(j)) c.cp[j] = ord[pos.indexOf(j)];
    else c.cp[j] = rest[ri++];
  }
}
// URtoUL: which 3 of the 12 slots hold edges 0..2, times order.
function urtoulGet(c) {
  positionsOf(c.ep, 0, 2, _pos);
  for (let t = 0; t < 3; t++) _ord[t] = c.ep[_pos[t]];
  return combRank(_pos.slice(0, 3)) * 6 + permRank(_ord.slice(0, 3), [0, 1, 2]);
}
function urtoulSet(c, idx) {
  c.cp = [0, 1, 2, 3, 4, 5, 6, 7]; c.co = [0, 0, 0, 0, 0, 0, 0, 0];
  c.ep = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]; c.eo = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];
  const pos = combUnrank((idx / 6) | 0, 3, 12, new Array(3));
  const ord = permUnrank(idx % 6, 3, [0, 1, 2], new Array(3));
  const rest = [3, 4, 5, 6, 7, 8, 9, 10, 11];
  let ri = 0;
  const inPos = new Set(pos);
  for (let j = 0; j < 12; j++) {
    if (inPos.has(j)) c.ep[j] = ord[pos.indexOf(j)];
    else c.ep[j] = rest[ri++];
  }
}
// UBtoDF: which 3 of the 12 slots hold edges 3..5, times order.
function ubtodfGet(c) {
  positionsOf(c.ep, 3, 5, _pos);
  for (let t = 0; t < 3; t++) _ord[t] = c.ep[_pos[t]];
  return combRank(_pos.slice(0, 3)) * 6 + permRank(_ord.slice(0, 3), [3, 4, 5]);
}
function ubtodfSet(c, idx) {
  c.cp = [0, 1, 2, 3, 4, 5, 6, 7]; c.co = [0, 0, 0, 0, 0, 0, 0, 0];
  c.ep = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]; c.eo = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];
  const pos = combUnrank((idx / 6) | 0, 3, 12, new Array(3));
  const ord = permUnrank(idx % 6, 3, [3, 4, 5], new Array(3));
  const rest = [0, 1, 2, 6, 7, 8, 9, 10, 11];
  let ri = 0;
  const inPos = new Set(pos);
  for (let j = 0; j < 12; j++) {
    if (inPos.has(j)) c.ep[j] = ord[pos.indexOf(j)];
    else c.ep[j] = rest[ri++];
  }
}
// URtoDF: which 6 of the 12 slots hold edges 0..5, times order. Inside H
// the six sit in the 8 non-slice slots, so the index is < 28*720 = 20160.
function urtodfGet(c) {
  positionsOf(c.ep, 0, 5, _pos);
  for (let t = 0; t < 6; t++) _ord[t] = c.ep[_pos[t]];
  return combRank(_pos.slice(0, 6)) * 720 + permRank(_ord.slice(0, 6), [0, 1, 2, 3, 4, 5]);
}
function urtodfSet(c, idx) {
  c.cp = [0, 1, 2, 3, 4, 5, 6, 7]; c.co = [0, 0, 0, 0, 0, 0, 0, 0];
  c.ep = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]; c.eo = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];
  const pos = combUnrank((idx / 720) | 0, 6, 12, new Array(6));
  const ord = permUnrank(idx % 720, 6, [0, 1, 2, 3, 4, 5], new Array(6));
  const rest = [6, 7, 8, 9, 10, 11];
  let ri = 0;
  const inPos = new Set(pos);
  for (let j = 0; j < 12; j++) {
    if (inPos.has(j)) c.ep[j] = ord[pos.indexOf(j)];
    else c.ep[j] = rest[ri++];
  }
}

function cornerParity(c) {
  let s = 0;
  for (let i = 7; i >= 1; i--) for (let j = i - 1; j >= 0; j--) if (c.cp[j] > c.cp[i]) s++;
  return s % 2;
}

// ---------------------------------------------------------------- tables

const N_TWIST = 2187, N_FLIP = 2048, N_FRTOBR = 11880, N_SLICE = 495;
const N_URFTODLF = 20160, N_URTODF = 20160, N_URTOUL = 1320, N_UBTODF = 1320;

// Phase-2 moves: U, U2, U', R2, F2, D, D2, D', L2, B2.
const MOVES2 = [0, 1, 2, 4, 7, 9, 10, 11, 13, 16];

// Moves allowed after a move of face f (no face twice running; opposite
// faces only in the order U-D, R-L, F-B, so commuting pairs appear once).
const NEXT1 = [];
const NEXT2 = [];
for (let last = 0; last <= 6; last++) {
  const a1 = [], a2 = [];
  for (let face = 0; face < 6; face++) {
    if (last === 6 || (face !== last && face !== last - 3)) {
      for (let p = 0; p < 3; p++) a1.push(face * 3 + p);
    }
  }
  for (const m of MOVES2) {
    const face = (m / 3) | 0;
    if (last === 6 || (face !== last && face !== last - 3)) a2.push(m);
  }
  NEXT1.push(Int8Array.from(a1));
  NEXT2.push(Int8Array.from(a2));
}

// Quarter turns flip corner parity, half turns do not.
const PARITY_MOVE = [];
for (let p = 0; p < 2; p++) {
  PARITY_MOVE[p] = new Uint8Array(18);
  for (let m = 0; m < 18; m++) PARITY_MOVE[p][m] = p ^ (m % 3 === 1 ? 0 : 1);
}

const T = {};
let tablesReady = false;

function buildMoveTable(size, setFn, getFn, part) {
  const table = new Int32Array(size * 18);
  const c = new Cube();
  for (let i = 0; i < size; i++) {
    setFn(c, i);
    for (let f = 0; f < 6; f++) {
      for (let p = 0; p < 3; p++) {
        if (part === 'c') c.cornerMultiply(BASIC[f]); else c.edgeMultiply(BASIC[f]);
        table[i * 18 + f * 3 + p] = getFn(c);
      }
      if (part === 'c') c.cornerMultiply(BASIC[f]); else c.edgeMultiply(BASIC[f]);
    }
  }
  return table;
}

// Breadth-first distances from 0. `step` runs once per state (not per
// move) and loops the moves with the transition arithmetic inline, so the
// hot loop has no closure call per transition.
function bfs(size, step) {
  const dist = new Uint8Array(size).fill(255);
  const q = new Int32Array(size);
  dist[0] = 0;
  q[0] = 0;
  let head = 0, tail = 1;
  while (head < tail) {
    const i = q[head++];
    tail = step(i, dist[i] + 1, dist, q, tail);
  }
  return dist;
}

export function initTables() {
  if (tablesReady) return;
  T.twist = buildMoveTable(N_TWIST, twistSet, twistGet, 'c');
  T.flip = buildMoveTable(N_FLIP, flipSet, flipGet, 'e');
  T.frtobr = buildMoveTable(N_FRTOBR, frtobrSet, frtobrGet, 'e');
  T.urftodlf = buildMoveTable(N_URFTODLF, urftodlfSet, urftodlfGet, 'c');
  T.urtodf = buildMoveTable(N_URTODF, urtodfSet, urtodfGet, 'e');
  T.urtoul = buildMoveTable(N_URTOUL, urtoulSet, urtoulGet, 'e');
  T.ubtodef = buildMoveTable(N_UBTODF, ubtodfSet, ubtodfGet, 'e');
  // Slice-only transition (which slots hold slice edges), from the FRtoBR
  // table with the permutation part fixed at 0: the slot set after a move
  // depends only on the slot set before it.
  T.sliceTrans = new Int16Array(N_SLICE * 18);
  for (let s = 0; s < N_SLICE; s++) {
    for (let m = 0; m < 18; m++) T.sliceTrans[s * 18 + m] = (T.frtobr[(s * 24) * 18 + m] / 24) | 0;
  }
  T.sliceFlip = bfs(N_SLICE * N_FLIP, (i, d, dist, q, tail) => {
    const slice = i % N_SLICE, flip = (i / N_SLICE) | 0;
    for (let m = 0; m < 18; m++) {
      const j = T.flip[flip * 18 + m] * N_SLICE + T.sliceTrans[slice * 18 + m];
      if (dist[j] === 255) { dist[j] = d; q[tail++] = j; }
    }
    return tail;
  });
  T.sliceTwist = bfs(N_SLICE * N_TWIST, (i, d, dist, q, tail) => {
    const slice = i % N_SLICE, twist = (i / N_SLICE) | 0;
    for (let m = 0; m < 18; m++) {
      const j = T.twist[twist * 18 + m] * N_SLICE + T.sliceTrans[slice * 18 + m];
      if (dist[j] === 255) { dist[j] = d; q[tail++] = j; }
    }
    return tail;
  });
  // Orientation-only distance (twist + flip, slice ignored): the third leg
  // of the phase-1 bound. Cheap to build (4.5M states, max depth 9) and it
  // tightens the bound exactly where the slice tables are loose.
  T.twistFlip = bfs(N_TWIST * N_FLIP, (i, d, dist, q, tail) => {
    const flip = i % N_FLIP, twist = (i / N_FLIP) | 0;
    for (let m = 0; m < 18; m++) {
      const j = T.twist[twist * 18 + m] * N_FLIP + T.flip[flip * 18 + m];
      if (dist[j] === 255) { dist[j] = d; q[tail++] = j; }
    }
    return tail;
  });
  // In phase 2 the slice edges stay in the middle layer, so the FRtoBR
  // index is just its permutation part (0..23).
  T.sliceUrfParity = bfs(24 * N_URFTODLF * 2, (i, d, dist, q, tail) => {
    const parity = i % 2, sperm = ((i / 2) | 0) % 24, urf = ((i / 2 / 24) | 0);
    for (let k = 0; k < MOVES2.length; k++) {
      const m = MOVES2[k];
      const j = (T.urftodlf[urf * 18 + m] * 24 + T.frtobr[sperm * 18 + m]) * 2 + PARITY_MOVE[parity][m];
      if (dist[j] === 255) { dist[j] = d; q[tail++] = j; }
    }
    return tail;
  });
  T.sliceUrdfParity = bfs(24 * N_URTODF * 2, (i, d, dist, q, tail) => {
    const parity = i % 2, sperm = ((i / 2) | 0) % 24, urdf = ((i / 2 / 24) | 0);
    for (let k = 0; k < MOVES2.length; k++) {
      const m = MOVES2[k];
      const j = (T.urtodf[urdf * 18 + m] * 24 + T.frtobr[sperm * 18 + m]) * 2 + PARITY_MOVE[parity][m];
      if (dist[j] === 255) { dist[j] = d; q[tail++] = j; }
    }
    return tail;
  });
  // Merge (URtoUL, UBtoDF) -> URtoDF: the two 3-edge coordinates together
  // place all six edges 0..5, which is exactly the URtoDF coordinate.
  T.merge = new Int32Array(336 * 336);
  const posA = [], ordA = [], posB = [], ordB = [];
  for (let x = 0; x < 336; x++) {
    posA[x] = combUnrank((x / 6) | 0, 3, 12, new Array(3));
    ordA[x] = permUnrank(x % 6, 3, [0, 1, 2], new Array(3));
    posB[x] = combUnrank((x / 6) | 0, 3, 12, new Array(3));
    ordB[x] = permUnrank(x % 6, 3, [3, 4, 5], new Array(3));
  }
  const ep = new Array(12);
  const c = new Cube();
  for (let x = 0; x < 336; x++) {
    for (let y = 0; y < 336; y++) {
      let bad = false;
      const used = new Set(posA[x]);
      for (const p of posB[y]) if (used.has(p)) { bad = true; break; }
      if (bad) { T.merge[x * 336 + y] = -1; continue; }
      for (let j = 0; j < 12; j++) ep[j] = -1;
      for (let t = 0; t < 3; t++) { ep[posA[x][t]] = ordA[x][t]; ep[posB[y][t]] = ordB[y][t]; }
      let r = 6;
      for (let j = 0; j < 12; j++) if (ep[j] === -1) ep[j] = r++;
      c.ep = ep.slice();
      T.merge[x * 336 + y] = urtodfGet(c);
    }
  }
  tablesReady = true;
}

// ---------------------------------------------------------------- search

// Per-phase-1-depth passes; phase 2 by iterative deepening from its lower
// bound. With first=true it stops at the first solution found (used by the
// bounded fallback); otherwise it keeps improving while nodes remain.
export function solve(cube, { maxLength = 22, nodes = Infinity, first = false } = {}) {
  initTables();
  const { twist, flip, frtobr, urftodlf, urtoul, ubtodef, urtodf, sliceFlip, sliceTwist, twistFlip, sliceUrfParity, sliceUrdfParity, merge } = T;
  const flip0 = flipGet(cube), twist0 = twistGet(cube), frtobr0 = frtobrGet(cube);
  const slice0 = (frtobr0 / 24) | 0, parity0 = cornerParity(cube);
  const urftodlf0 = urftodlfGet(cube), urtoul0 = urtoulGet(cube), ubtodf0 = ubtodfGet(cube);

  const path = new Int8Array(64);
  let best = null, bestLen = maxLength + 1, spent = 0, stop = false;

  // Lazy third leg: twistFlip is consulted only when the slice tables
  // do not already prune, so pruned nodes pay for two lookups, not three.
  const dist1 = (fl, tw, sl, togo) => {
    const a = sliceFlip[fl * N_SLICE + sl], b = sliceTwist[tw * N_SLICE + sl];
    const m = a > b ? a : b;
    if (m > togo) return m;
    const c = twistFlip[tw * N_FLIP + fl];
    return c > m ? c : m;
  };
  const dist2 = (ud, uf, sp, pa) => {
    const a = sliceUrdfParity[(ud * 24 + sp) * 2 + pa], b = sliceUrfParity[(uf * 24 + sp) * 2 + pa];
    return a > b ? a : b;
  };

  function phase2(depth, togo, urdf, urf, sperm, parity, last) {
    if (++spent > nodes) { stop = true; return false; }
    if (togo === 0) return urdf === 0 && urf === 0 && sperm === 0 && parity === 0;
    if (dist2(urdf, urf, sperm, parity) > togo) return false;
    const next = NEXT2[last];
    for (let k = 0; k < next.length; k++) {
      const m = next[k];
      path[depth] = m;
      if (phase2(depth + 1, togo - 1, urtodf[urdf * 18 + m], urftodlf[urf * 18 + m], frtobr[sperm * 18 + m], PARITY_MOVE[parity][m], (m / 3) | 0)) return true;
      if (stop) return false;
    }
    return false;
  }

  // Replay the phase-1 path to get the phase-2 starting coordinates.
  function startPhase2(d1) {
    let urf = urftodlf0, sperm = frtobr0, parity = parity0, uul = urtoul0, ubd = ubtodf0;
    for (let i = 0; i < d1; i++) {
      const m = path[i];
      urf = urftodlf[urf * 18 + m];
      sperm = frtobr[sperm * 18 + m];
      parity = PARITY_MOVE[parity][m];
      uul = urtoul[uul * 18 + m];
      ubd = ubtodef[ubd * 18 + m];
    }
    const urdf = merge[uul * 336 + ubd];
    if (urdf < 0) return false;
    const last = d1 === 0 ? 6 : (path[d1 - 1] / 3) | 0;
    const d2min = dist2(urdf, urf, sperm, parity);
    for (let d2 = d2min; d1 + d2 < bestLen; d2++) {
      if (phase2(d1, d2, urdf, urf, sperm, parity, last)) {
        best = Array.from(path.subarray(0, d1 + d2));
        bestLen = d1 + d2;
        if (first) stop = true;
        return true;
      }
      if (stop) return false;
    }
    return false;
  }

  function phase1(depth, togo, fl, tw, sl, last) {
    if (++spent > nodes) { stop = true; return; }
    if (togo === 0) {
      // Skip when the last phase-1 move is already a phase-2 move: the cube
      // was in H one move earlier, so the same solution is found at the
      // shorter phase-1 depth instead.
      if (dist1(fl, tw, sl, 0) === 0 && (depth === 0 || !MOVES2.includes(path[depth - 1]))) startPhase2(depth);
      return;
    }
    if (dist1(fl, tw, sl, togo) > togo) return;
    const next = NEXT1[last];
    for (let k = 0; k < next.length; k++) {
      const m = next[k];
      path[depth] = m;
      phase1(depth + 1, togo - 1, flip[fl * 18 + m], twist[tw * 18 + m], T.sliceTrans[sl * 18 + m], (m / 3) | 0);
      if (stop) return;
    }
  }

  for (let d1 = 0; d1 < bestLen && !stop; d1++) phase1(0, d1, flip0, twist0, slice0, 6);
  return { moves: best, nodes: Math.min(spent, nodes) };
}

// One search with a node budget: it finds a first solution and keeps
// improving it while nodes remain. If the budget somehow finds nothing
// (a cube far harder than any in the practice set), fall back to a
// first-solution-only run with a small bounded budget, so we always answer
// and the fallback can never blow the wall the way an unbounded retry
// would.
export function solveCube(cube, perCube) {
  let r = solve(cube, { maxLength: 22, nodes: perCube, first: false });
  if (!r.moves) r = solve(cube, { maxLength: 22, nodes: 3000000, first: true });
  return r;
}

export { twistGet, flipGet, frtobrGet, urftodlfGet, urtoulGet, ubtodfGet, urtodfGet, twistSet, flipSet, frtobrSet, urftodlfSet, urtoulSet, ubtodfSet, urtodfSet };
