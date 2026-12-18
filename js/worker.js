/* Runs the assembly in the background so the page stays responsive. */
importScripts('pipeline.js', 'runner.js');
const R = self.CanuRunner.create(function (m) { self.postMessage(m); });
self.onmessage = function (e) {
  const m = e.data;
  try {
    if (m.cmd === 'init') R.init(m);
    else if (m.cmd === 'step') R.step(m.step);
  } catch (err) {
    self.postMessage({ type: 'error', text: String(err && err.message || err), stack: String(err && err.stack || '') });
  }
};
