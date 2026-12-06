// Whole-cube rotations, for solving the same cube with a different pair of
// faces as the phase-1 U/D axis. A rotation is a rigid motion of the cube:
// it moves facelets (identified by 3D position + outward normal) and
// renames the centre colours so the facelet string keeps the standard
// convention (each face's centre carries that face's letter).
//
// The three axes are: identity (U/D as-is), rho1 (a +90deg turn about the
// F axis, so the old R face becomes the new U face), and rho2 (a -90deg
// turn about the R axis, so the old F face becomes the new U face).
// Solving the rotated cube and mapping its moves back (each rotated move
// is the same power on the face the rotation took it from) solves the
// original.

const FACES = 'URFDLB';
const NORMAL = [[0, 1, 0], [1, 0, 0], [0, 0, 1], [0, -1, 0], [-1, 0, 0], [0, 0, -1]];

// (position, normal) of facelet i, in cube coordinates: +x R, +y U, +z F.
// Rows/cols follow the kit's net: for R/F/L/B faces U is up; for U, F is
// at the bottom of the picture; for D, F is at the top.
function faceletPN(i) {
  const face = (i / 9) | 0, r = ((i % 9) / 3) | 0, c = i % 3;
  let p;
  switch (face) {
    case 0: p = [c - 1, 1, r - 1]; break;      // U
    case 1: p = [1, 1 - r, 1 - c]; break;      // R
    case 2: p = [c - 1, 1 - r, 1]; break;      // F
    case 3: p = [c - 1, -1, 1 - r]; break;     // D
    case 4: p = [-1, 1 - r, c - 1]; break;     // L
    default: p = [1 - c, 1 - r, -1]; break;    // B
  }
  return [p, NORMAL[face]];
}
const PN = Array.from({ length: 54 }, (_, i) => faceletPN(i));
const KEY = new Map(PN.map(([p, n], i) => [p.join(',') + '|' + n.join(','), i]));

// Each rotation: inv maps a new (position|normal) to the old one it came
// from; rename maps an old centre letter to the letter of the face that
// centre now sits on; back maps a rotated move face to the original face.
const ROT = [
  {
    inv: (x, y, z) => [x, y, z],
    rename: { U: 'U', R: 'R', F: 'F', D: 'D', L: 'L', B: 'B' },
    back: { U: 'U', R: 'R', F: 'F', D: 'D', L: 'L', B: 'B' },
  },
  {
    // About the F axis, +90deg: U->L, R->U, D->R, L->D. New U is old R.
    inv: (x, y, z) => [y, -x, z],
    rename: { U: 'L', R: 'U', D: 'R', L: 'D', F: 'F', B: 'B' },
    back: { U: 'R', R: 'D', D: 'L', L: 'U', F: 'F', B: 'B' },
  },
  {
    // About the R axis, -90deg: U->B, F->U, D->F, B->D. New U is old F.
    inv: (x, y, z) => [x, -z, y],
    rename: { U: 'B', F: 'U', D: 'F', B: 'D', R: 'R', L: 'L' },
    back: { U: 'F', F: 'D', D: 'B', B: 'U', R: 'R', L: 'L' },
  },
];

export function rotateFacelets(s, axis) {
  const { inv, rename } = ROT[axis];
  const t = new Array(54);
  for (let i = 0; i < 54; i++) {
    const [p, n] = PN[i];
    const q = inv(p[0], p[1], p[2]);
    const m = inv(n[0], n[1], n[2]);
    const j = KEY.get(q.join(',') + '|' + m.join(','));
    t[i] = rename[s[j]];
  }
  return t.join('');
}

// Move numbers (face*3+power) found for the rotated cube, back in the
// original cube's coordinates. A proper rotation keeps the turn direction.
export function mapMovesBack(moves, axis) {
  const { back } = ROT[axis];
  return moves.map((m) => FACES.indexOf(back[FACES[(m / 3) | 0]]) * 3 + (m % 3));
}
