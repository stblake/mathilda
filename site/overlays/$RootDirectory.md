### Worked examples

```mathematica
In[1]:= $RootDirectory  (* on macOS and Linux *)
In[2]:= ParentDirectory[$RootDirectory] === $RootDirectory  (* the root is its own parent *)
In[3]:= ParentDirectory[Directory[], 100] === $RootDirectory  (* going up far enough always ends there *)
In[4]:= FileNameJoin[{$RootDirectory, "tmp", "data.txt"}]  (* build an absolute file name *)
In[5]:= FileNames["tmp", $RootDirectory]  (* search the top level only *)
```

### Notes

`$RootDirectory` is the top of the file system: `"/"` on Unix systems, and the root of the
system drive, normally `"C:\\"`, on Windows. Windows has one root per drive, and the variable
names only that of the system drive.
