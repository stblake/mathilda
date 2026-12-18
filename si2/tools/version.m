(* Writes the TeX macro \sitwoversion: the $Version of the Mathilda that
   generated the book's transcripts.  Run by the Makefile into generated/version.tex. *)
Print["\\def\\sitwoversion{" <> $Version <> "}"]
