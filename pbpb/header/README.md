# pbpb/header/

ROOT dictionary for the custom `UCharVecVec` (`std::vector<std::vector<unsigned char>>`)
type used by the VertexComposite TTree branches in the PbPb ntuples.

## Files

| File | Purpose |
|---|---|
| `UCharVecVec.h` | type declaration |
| `UCharVecVec_LinkDef.h` | ROOT dictionary linkdef |
| `UCharVecVec_Dict.cxx` | generated dictionary source (from `rootcling`) |
| `UCharVecVec_Dict_rdict.pcm` | precompiled module |
| `libDict.so` | compiled shared library — loaded by every pbpb stage via `gSystem->Load(...)` |

## Rebuild

The `.so` and `.pcm` here are compiled against a specific ROOT version. If
you change ROOT (or move to a different platform), regenerate:

```bash
cd pbpb/header
rootcling -f UCharVecVec_Dict.cxx UCharVecVec.h UCharVecVec_LinkDef.h
g++ -shared -fPIC -o libDict.so UCharVecVec_Dict.cxx $(root-config --cflags --libs)
```
