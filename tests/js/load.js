// Loads the browser scripts (plain scripts defining `const X = ...` globals) into Node,
// the same way validation/validate-s1-s3.js does: eval with 'const X' -> 'X'.
const fs = require('fs');
const path = require('path');

const ROOT = path.join(__dirname, '..', '..');

function loadGlobal(file, name, scope) {
    const code = fs.readFileSync(path.join(ROOT, file), 'utf8');
    return scope(code.replace('const ' + name, name));
}

function loadDataProcessor() {
    let DataProcessor;
    eval(loadGlobal('data.js', 'DataProcessor', c => c)); // eslint-disable-line no-eval
    return DataProcessor;
}

function loadApi() {
    const DataProcessor = loadDataProcessor(); // api.js references the DataProcessor global
    let UFVApi;
    eval(loadGlobal('api.js', 'UFVApi', c => c)); // eslint-disable-line no-eval
    return UFVApi;
}

function loadAnalysis() {
    const DataProcessor = loadDataProcessor(); // analysis.js references the DataProcessor global
    let UFVAnalysis;
    eval(loadGlobal('analysis.js', 'UFVAnalysis', c => c)); // eslint-disable-line no-eval
    return UFVAnalysis;
}

function loadExport() {
    const DataProcessor = loadDataProcessor(); // export.js references the DataProcessor global
    let UFVExport;
    eval(loadGlobal('export.js', 'UFVExport', c => c)); // eslint-disable-line no-eval
    return UFVExport;
}

function loadHeatmap() {
    let UFVHeatmap;
    eval(loadGlobal('heatmap.js', 'UFVHeatmap', c => c)); // eslint-disable-line no-eval
    return UFVHeatmap;
}

function loadShare() {
    let UFVShare;
    eval(loadGlobal('share.js', 'UFVShare', c => c)); // eslint-disable-line no-eval
    return UFVShare;
}

module.exports = { loadDataProcessor, loadApi, loadAnalysis, loadHeatmap, loadExport, loadShare };
