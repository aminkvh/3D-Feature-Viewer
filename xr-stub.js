// UniProt's Permissions-Policy header blocks xr-spatial-tracking at the top-frame level,
// which propagates to our iframe regardless of the allow attribute. Mol* probes navigator.xr
// on startup and triggers a policy-violation console error. Pre-stub the property as undefined
// so Mol* sees no XR support without touching the blocked API.
// Kept in its own file: the sandbox CSP (script-src 'self') blocks inline scripts. Load before lib/molstar.js.
try {
    Object.defineProperty(navigator, 'xr', { get: () => undefined, configurable: true });
} catch (_) {}
