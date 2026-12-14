const assert = require('node:assert/strict');
const fs = require('node:fs');
const vm = require('node:vm');
const handlers = {}, messages = {}, frames = [], storage = new Map();
const project = {value: 'rna/A'};
let cards, visible = true;
const host = {
  querySelectorAll: () => cards,
  getClientRects: () => visible ? [1] : []
};
const document = {getElementById: id => ({project_id: project, run_step_cards: host})[id]};
const window = {
  jQuery: () => ({one: (name, fn) => handlers[name] = fn, on: (name, ...args) => handlers[name] = args.pop()}),
  requestAnimationFrame: fn => frames.push(fn),
  sessionStorage: {setItem: (key, val) => storage.set(key, val)}
};
const Shiny = {addCustomMessageHandler: (name, fn) => messages[name] = fn};
vm.runInNewContext(fs.readFileSync('www/explorer-navigation.js', 'utf8'), {document, window, Shiny});
handlers['shiny:connected']();
function panel(step, open = false, id = step) {
  return {id, open, dataset: {statusStep: step}, contains: () => false, getClientRects: () => [1]};
}
function complete(step, order, id = project.value) {
  messages['codespring-step-complete']({project: id, step, order});
}
const order = ['Cutadapt', 'FastQC', 'Bowtie2', 'MACS2'];
cards = [panel('Cutadapt', true), panel('FastQC'), panel('Bowtie2', true), panel('MACS2')];
complete('Cutadapt', order, 'another-project');
assert(cards[0].open && !cards[1].open);
complete('Cutadapt', order);
assert(!cards[0].open && cards[1].open && cards[2].open);
assert.equal(storage.get('codespring-tool-panel:rna/A:FastQC'), 'open');
assert.equal(storage.get('codespring-tool-panel:rna/A:Cutadapt'), 'closed');
// Completion on another tab waits for the user to return.
visible = false;
complete('FastQC', order);
assert(cards[1].open);
visible = true;
handlers['shown.bs.tab']();
assert(!cards[1].open && cards[2].open);
// Auxiliary actions and unrelated accordions stay as the user left them.
const repair = panel('Bowtie2', true, 'repair');
cards.splice(3, 0, repair);
handlers.click.call({closest: () => repair});
complete('Bowtie2', order);
assert(!repair.open && cards[2].open && cards[4].open);
complete('MACS2', order);
assert(!cards[4].open);
// Processed input may transition directly from inspection to annotation in a new render.
const importOrder = ['Input inspection', 'QC', 'PCA', 'Annotate'];
cards = [panel('Input inspection', true)];
complete('Input inspection', importOrder);
assert(cards[0].open);
cards = [panel('QC'), panel('Annotate')];
cards[0].getClientRects = () => [];
handlers['shiny:value']({name:'run_step_cards'}); frames.shift()();
assert(!cards[0].open && cards[1].open);
// A project change discards a completion that was waiting on another tab.
visible = false;
complete('Annotate', importOrder);
handlers.change(); project.value = 'rna/B'; visible = true;
handlers['shown.bs.tab']();
assert(cards[1].open);
console.log('Pipeline accordion completion, project scope and dynamic layouts passed.');
