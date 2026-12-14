const fs = require('fs');
const vm = require('vm');
const assert = require('assert');
const handlers = {};
let indicator, pending;
const document = {
  createElement: () => ({setAttribute() {}}),
  body: {appendChild: el => { indicator = el; }}
};
const window = {
  setTimeout: callback => {pending = callback; return 1;},
  clearTimeout: () => {pending = null;},
  jQuery: arg => {
    if (typeof arg === 'function') return arg();
    return {on: (events, callback) => events.split(' ').forEach(event => {handlers[event] = callback;})};
  }
};
vm.runInNewContext(fs.readFileSync('www/loading-feedback.js', 'utf8'), {window, document});
handlers['shiny:busy']();
assert(indicator.hidden);
handlers['shiny:idle']();
assert.equal(pending, null);
handlers['shiny:busy'](); pending();
assert.equal(indicator.hidden, false);
handlers['shiny:idle']();
assert(indicator.hidden);
handlers['shiny:busy'](); pending();
handlers['shiny:disconnected']();
assert(indicator.hidden);
console.log('Loading feedback delay and cleanup passed.');
