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
const document = {
  getElementById: id => ({project_id: project, run_step_cards: host})[id],
  addEventListener: (name, callback) => handlers[name] = callback
};
const window = {
  jQuery: () => ({one: (name, fn) => handlers[name] = fn, on: (name, ...args) => handlers[name] = args.pop()}),
  requestAnimationFrame: fn => frames.push(fn),
  sessionStorage: {setItem: (key, val) => storage.set(key, val)}
};
const Shiny = {addCustomMessageHandler: (name, fn) => messages[name] = fn};
class HTMLIFrameElement {}
vm.runInNewContext(fs.readFileSync('www/explorer-navigation.js', 'utf8'), {document, window, Shiny, HTMLIFrameElement});
// Same-document report links must scroll the report; MultiQC's own tabs
// keep their Bootstrap click behavior.
const frame = new HTMLIFrameElement();
let reportClick, scrolled = 0;
frame.classList = {contains: name => name === 'csl-html-report'};
frame.contentDocument = {
  location: {pathname: 'srcdoc'},
  addEventListener: (name, callback) => { if (name === 'click') reportClick = callback; },
  getElementById: id => id === 'fragment_lengths' && {scrollIntoView: () => scrolled++}
};
handlers.load({target: frame});
let consumed = false;
const link = {target: '', getAttribute: () => '#fragment_lengths', hasAttribute: () => false};
const click = {button: 0, target: {closest: () => link}, preventDefault: () => { consumed = true; }};
reportClick(click);
assert(consumed && scrolled === 1);
consumed = false;
link.hasAttribute = name => name === 'data-bs-toggle';
reportClick(click);
assert(!consumed && scrolled === 1);
handlers['shiny:connected']();
function panel(step, open = false, id = step) {
  return {id, open, dataset: {statusStep: step}, contains: () => false, getClientRects: () => [1]};
}
function complete(step, order, id = project.value, sourceId = step) {
  messages['codespring-step-complete']({project: id, step, sourceId, order});
}
function submit(step, id = project.value, sourceId = step) {
  messages['codespring-step-submitted']({project: id, step, sourceId});
}
const order = ['Cutadapt', 'FastQC', 'Bowtie2', 'MACS2'];
cards = [panel('Cutadapt', true), panel('FastQC'), panel('Bowtie2', true), panel('MACS2')];
// Only a submission confirmed for this project affects its settings.
submit('Cutadapt', 'another-project');
complete('Cutadapt', order, 'another-project');
assert(cards[0].open && !cards[1].open);
const submitButton = {};
let focused = false;
document.activeElement = submitButton;
cards[0].contains = el => el === submitButton;
cards[0].querySelector = () => ({focus: () => { focused = true; document.activeElement = null; }});
submit('Cutadapt');
assert(!cards[0].open && !cards[1].open && cards[2].open && focused);
assert.equal(storage.get('codespring-tool-panel:rna/A:Cutadapt'), 'closed');
// Manual reopening while the job is running survives tab and output updates.
cards[0].open = true;
handlers['shown.bs.tab']();
handlers['shiny:value']({name:'run_step_cards'});
assert(cards[0].open && !cards[1].open && !frames.length);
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
submit('Bowtie2', project.value, 'repair');
assert(!repair.open && cards[2].open && !cards[4].open);
// Reopening the accepted alias and a rejected attempt from the main Bowtie2
// panel must still route completion to the originally accepted alias.
repair.open = true;
complete('Bowtie2', order, project.value, 'repair');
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
console.log('Pipeline accordion submission, manual reopening, completion and project scope passed.');
