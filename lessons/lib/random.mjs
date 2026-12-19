// Reproducible random numbers for the lessons.
//
// MRG32k3a (P. L'Ecuyer, "Good parameters and implementations for combined multiple
// recursive random number generators", Operations Research 47(1), 1999), the generator
// of RngStreams, SSJ and RandomDataStreams.jl. The products stay below 2^53, so the
// computation in double precision is exact. With the default seed, the first draws are
// those of RngStreams' first stream (0.1270111501..., 0.3185275653...).
//
// normal() uses the Box–Muller transform: from two independent uniforms u1, u2 on (0, 1),
// sqrt(-2 ln u1) cos(2 pi u2) and sqrt(-2 ln u1) sin(2 pi u2) are two independent
// standard normal variables.

const M1 = 4294967087, M2 = 4294944443;
const A12 = 1403580, A13N = 810728, A21 = 527612, A23N = 1370589;
const NORM = 1 / (M1 + 1);

export class MRG32k3a {
  constructor(seed = [12345, 12345, 12345, 12345, 12345, 12345]) {
    if (seed.length !== 6) throw new Error('MRG32k3a needs a seed of six integers');
    this.s = seed.slice();
    this.spare = null;   // the second normal of the last Box–Muller pair
  }

  // A uniform number on (0, 1): never 0, never 1.
  uniform() {
    const s = this.s;
    let p1 = A12 * s[1] - A13N * s[0];
    p1 -= Math.floor(p1 / M1) * M1;
    s[0] = s[1]; s[1] = s[2]; s[2] = p1;
    let p2 = A21 * s[5] - A23N * s[3];
    p2 -= Math.floor(p2 / M2) * M2;
    s[3] = s[4]; s[4] = s[5]; s[5] = p2;
    return (p1 > p2 ? p1 - p2 : p1 - p2 + M1) * NORM;
  }

  // A normal number with mean mu and standard deviation sigma.
  normal(mu = 0, sigma = 1) {
    if (this.spare !== null) {
      const z = this.spare;
      this.spare = null;
      return mu + sigma * z;
    }
    const r = Math.sqrt(-2 * Math.log(this.uniform()));
    const a = 2 * Math.PI * this.uniform();
    this.spare = r * Math.sin(a);
    return mu + sigma * r * Math.cos(a);
  }
}
