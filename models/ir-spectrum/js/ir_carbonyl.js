// SPDX-License-Identifier: MIT
// Condensed-phase peak-list calibration. Values and windows are from the December 4 pilot.
(function (root) {
  'use strict';

  var types = [
    { name: 'アミド', group: 'CO_AMIDE', smarts: '[NX3][CX3](=O)[#6]', shift: 28, lo: 1610, hi: 1710 },
    { name: 'エステル', group: 'CO_ESTER', smarts: '[#6][CX3](=O)[OX2][CX4]', shift: 8, lo: 1700, hi: 1790 }
  ];

  function count(RDKit, mol, smarts) {
    var query = RDKit.get_qmol(smarts);
    try {
      var hits = JSON.parse(mol.get_substruct_matches(query));
      return Array.isArray(hits) ? hits.length : (hits && hits.atoms ? 1 : 0);
    } finally { query.delete(); }
  }

  function classify(RDKit, mol) {
    if (count(RDKit, mol, '[#6]=[#8]') !== 1) return null;
    return types.find(function (t) { return count(RDKit, mol, t.smarts) > 0; }) || null;
  }

  // Move only the assigned carbonyl components for this readout. Other bands can
  // overlap, so adding the fitted shift directly to a plotted maximum is incorrect.
  function estimate(type, mode, spectrum, q, gid, groupIds) {
    if (!type || (mode !== 'neat' && mode !== 'neat_trans')) return null;
    var ids = [];
    for (var i = 0; i < gid.length; i++) if (gid[i] === groupIds[type.group] && q.a[i] > 0) ids.push(i);
    if (!ids.length) return null;
    var height = -Infinity, position = null;
    for (var nu = type.lo - 30; nu <= type.hi + 30; nu += 5) {
      var change = 0;
      for (var k = 0; k < ids.length; k++) {
        var j = ids[k], halfWidth = q.w[j] / 2, d = nu - q.nu[j], shifted = d - type.shift;
        change += q.a[j] * halfWidth / Math.PI *
          (1 / (shifted * shifted + halfWidth * halfWidth) - 1 / (d * d + halfWidth * halfWidth));
      }
      var value = spectrum[(nu - 400) / 5] + change * Math.pow(1000 / nu, q.beta);
      if (value > height) { height = value; position = nu; }
    }
    return position;
  }

  var api = { classify: classify, estimate: estimate };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.IrCarbonyl = api;
})(typeof self !== 'undefined' ? self : this);
