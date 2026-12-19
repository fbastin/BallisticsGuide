// The static imports of a lesson's example, rewritten as await import(): shared/runner.mjs
// runs the example as an async function (see why there), where `import ... from` is a syntax
// error. Relative addresses are read from `base`, the example file's own address.
//
// `import { a, b as c } from "u";` and its kin, as statements that await import(): the
// bindings become constants of the function. Every replacement keeps the statement's line
// breaks, so that an error's line number is still the line in the editor.
const IMPORT = /^([ \t]*)import\s*(?:([\w$]+)\s*,?\s*)?(?:\*\s*as\s+([\w$]+)|\{([^}]*)\})?\s*(?:from\s*)?(["'])([^"']+)\5[ \t]*;?/gm;

export function rewrite(code, base) {
  return code.replace(IMPORT, (all, indent, def, ns, named, q, spec) => {
    const url = JSON.stringify(/^\.{1,2}\//.test(spec) ? new URL(spec, base).href : spec);
    const breaks = '\n'.repeat((all.match(/\n/g) || []).length);
    const parts = [];
    if (ns) parts.push(`const ${ns} = await import(${url});`);
    else if (def || named) {
      const tmp = '__m' + Math.random().toString(36).slice(2, 8);
      parts.push(`const ${tmp} = await import(${url});`);
      if (def) parts.push(`const ${def} = ${tmp}.default;`);
      if (named && named.trim()) {
        const fields = named.split(',').map(s => s.trim()).filter(Boolean)
          .map(s => s.replace(/^([\w$]+)\s+as\s+([\w$]+)$/, '$1: $2'));
        parts.push(`const { ${fields.join(', ')} } = ${tmp};`);
      }
    } else parts.push(`await import(${url});`);
    return indent + parts.join(' ') + breaks;
  });
}

