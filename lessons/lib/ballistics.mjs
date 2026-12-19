// The library of the guide, src/CompetitionBallistics.js, as an ES module for the lessons.
//
// The library is a classic script (UMD): in Node, imported from a module, it is CommonJS and
// its object is the default export; in a browser or a Web Worker, imported as a module, it
// exports nothing and sets globalThis.CompetitionBallistics. Either way the lessons get the
// same object, the one the site's calculator uses: no physics is written twice.
import * as lib from '../../src/CompetitionBallistics.js';

const CB = lib.default ?? globalThis.CompetitionBallistics;
export default CB;
export const { BallisticUtils, Atmosphere, DragModels, ExteriorBallistics, InteriorBallistics } = CB;
