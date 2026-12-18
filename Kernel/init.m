(* ::Package:: *)

(* Read by  <<DistillWick`  (or Needs["DistillWick`"]) when the package is installed  *)
(* in a directory on $Path, e.g. FileNameJoin[{$UserBaseDirectory, "Applications"}]. *)
(* It loads DistillWick.wl from the folder above this one.                          *)

Get[
  FileNameJoin[{ParentDirectory[DirectoryName[$InputFileName]], "DistillWick.wl"}],
  CharacterEncoding -> "UTF8"
]
