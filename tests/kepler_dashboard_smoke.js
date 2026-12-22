const fs=require('fs'),vm=require('vm'),assert=require('assert');
const html=fs.readFileSync('sample_results/kepler_case.html','utf8');
const js=html.match(/<script>([\s\S]*?)<\/script>/)[1];
class Element{constructor(){this.children=[];this.attrs={};this.style={};this.textContent="";this.checked=true}replaceChildren(){this.children=[]}append(e){this.children.push(e)}setAttribute(k,v){this.attrs[k]=v}addEventListener(name,handler){this[name]=handler}}
const nodes={};const doc={getElementById(id){return nodes[id]??=new Element()},createElement(){return new Element()},createElementNS(){return new Element()}};
vm.runInNewContext(js,{document:doc,Math,Object,Array,JSON});
assert.equal(nodes.p.textContent,"3.2300 days");assert.equal(nodes.error.textContent,"0.145%");
assert(nodes.plot.children.length>1405);
nodes.train.checked=false;nodes.train.change();
assert(nodes.plot.children.length<400);
assert(nodes.plot.children.length>288);
console.log("Real-data dashboard JS smoke test passed (train/holdout selector and metrics).");
