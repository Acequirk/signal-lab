const fs=require('fs'),vm=require('vm'),assert=require('assert');
const html=fs.readFileSync('sample_results/dashboard.html','utf8');
const js=html.match(/<script>([\s\S]*?)<\/script>/)[1];
class Element{constructor(){this.children=[];this.attrs={};this.textContent="";this.value="white"}replaceChildren(){this.children=[]}append(e){this.children.push(e)}setAttribute(k,v){this.attrs[k]=v}addEventListener(name,handler){this[name]=handler}}
const nodes={};const doc={getElementById(id){return nodes[id]??=new Element()},createElement(){return new Element()},createElementNS(){return new Element()}};
vm.runInNewContext(js,{document:doc,Math,Object,Array});
assert.equal(nodes.recall.textContent,"56.7%");assert.equal(nodes.fpr.textContent,"3.8%");assert.equal(nodes.comparison.children.length,2);
nodes.scenario.value="correlated";nodes.scenario.change();
assert.equal(nodes.recall.textContent,"35.4%");assert.equal(nodes.fpr.textContent,"4.6%");assert(nodes.fold.children.length>600);
console.log("Dashboard JS smoke tests passed, including scenario selector and rendered data.");
