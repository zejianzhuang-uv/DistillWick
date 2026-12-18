(* ::Package:: *)

(* ========================================================================== *)
(*  Installer for DistillWick                                                 *)
(*                                                                            *)
(*  Usage (the full command is in README.md, section Installation):           *)
(*    Import["https://raw.githubusercontent.com/zejianzhuang-uv/" <>          *)
(*      "DistillWick/main/install.m"];                                        *)
(*    InstallDistillWick[]                                                    *)
(*                                                                            *)
(*  The package goes to  $UserBaseDirectory/Applications/DistillWick.  An     *)
(*  existing installation there is deleted first, so the new version always   *)
(*  replaces the old one completely. Load the package with  <<DistillWick`    *)
(*  (in a new kernel session if an older version was already loaded).         *)
(*                                                                            *)
(*  Options:                                                                  *)
(*    "Source"           URL of a zip archive, a local zip file or a local    *)
(*                       directory (default: the main branch on GitHub)       *)
(*    "InstallDirectory" where the folder DistillWick is created              *)
(* ========================================================================== *)

InstallDistillWick::source = "`1` is not a URL, a zip file or a directory.";
InstallDistillWick::download = "Could not download `1`.";
InstallDistillWick::package = "No DistillWick.wl found in `1`.";

Options[InstallDistillWick] = {
  "Source" -> "https://github.com/zejianzhuang-uv/DistillWick/" <>
    "archive/refs/heads/main.zip",
  "InstallDirectory" -> FileNameJoin[{$UserBaseDirectory, "Applications"}]
};

InstallDistillWick[OptionsPattern[]] := Module[
  {source, target, tmp, zip, files, root},
  source = OptionValue["Source"];
  If[Head[source] === File, source = First[source]];
  target = FileNameJoin[{OptionValue["InstallDirectory"], "DistillWick"}];
  tmp = CreateDirectory[];

  (* 1. a URL is first downloaded to a local zip file *)
  zip = source;
  If[StringQ[source] && StringStartsQ[source, "http"],
    zip = Quiet[URLDownload[source, FileNameJoin[{tmp, "DistillWick.zip"}]]];
    If[Head[zip] =!= File,
      Message[InstallDistillWick::download, source];
      DeleteDirectory[tmp, DeleteContents -> True];
      Return[$Failed]
    ];
    zip = First[zip]
  ];

  (* 2. unpack a zip file; a directory is used as it is *)
  Which[
    StringQ[zip] && DirectoryQ[zip],
      files = FileNames["DistillWick.wl", zip],
    StringQ[zip] && FileExistsQ[zip],
      Quiet[ExtractArchive[zip, tmp]];
      files = FileNames["DistillWick.wl", tmp, Infinity],
    True,
      Message[InstallDistillWick::source, source];
      DeleteDirectory[tmp, DeleteContents -> True];
      Return[$Failed]
  ];
  If[files === {},
    Message[InstallDistillWick::package, source];
    DeleteDirectory[tmp, DeleteContents -> True];
    Return[$Failed]
  ];
  root = DirectoryName[First[files]];

  (* 3. delete the old installation, copy the new one *)
  If[DirectoryQ[target], DeleteDirectory[target, DeleteContents -> True]];
  CopyDirectory[root, target];

  (* 4. the loader read by <<DistillWick` *)
  If[!FileExistsQ[FileNameJoin[{target, "Kernel", "init.m"}]],
    Quiet[CreateDirectory[FileNameJoin[{target, "Kernel"}]]];
    Put[
      Unevaluated[Get[
        FileNameJoin[{ParentDirectory[DirectoryName[$InputFileName]], "DistillWick.wl"}],
        CharacterEncoding -> "UTF8"
      ]],
      FileNameJoin[{target, "Kernel", "init.m"}]
    ]
  ];

  DeleteDirectory[tmp, DeleteContents -> True];
  Print["DistillWick installed in ", target, ". Load it with <<DistillWick`"];
  target
];
