"""端点探测：mygene querymany / Ensembl REST lookup。"""
import json
import urllib.request

def post(url, payload):
    req = urllib.request.Request(url, data=json.dumps(payload).encode(),
                                 headers={"Content-Type": "application/json",
                                          "Accept": "application/json"})
    try:
        return json.load(urllib.request.urlopen(req, timeout=60))
    except Exception as e:
        return repr(e)

print("mygene:", post("https://mygene.info/v3/querymany",
                      {"q": ["ENSMUSG00000000028"], "scopes": "ensembl.gene",
                       "fields": "symbol", "species": "mouse"}))
print("ensembl:", post("https://rest.ensembl.org/lookup/id",
                       {"ids": ["ENSMUSG00000000028"]}))
