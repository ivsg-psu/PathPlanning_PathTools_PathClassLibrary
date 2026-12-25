# README_IMAGES.md

IVSG template: README_IMAGES v1.2 (2026-12-16)

This folder keeps, for the long term, the images the repo's documentation uses: the README and the Markdown documents in `Documents/`. Nothing else goes here.

## What goes here, and what does not

- **Here:** an image the README or a document in `Documents/` links to, kept as long as that document uses it.
- **Not here:** scratch pictures, pictures made for a review or a chat, test output, photos and other large files. A picture made for a review stays in the session's scratch folder (outside the repo) and is shown from there; it moves here, under its use's name, only when a document keeps it.

## Names: after the image's use, never a work item

Name each image after where it is used, so its name points to its document (Sean Brennan, 2026-12-14, VDClass L024: "Ideally, the image name should directly point to its usage"):

- **For a document:** `<DocTopic>_<what>.<ext>`, where `<DocTopic>` is the document's name without `Documentation_<Repo>_`. Example: `Documents/Documentation_Path_DemoExplanation_snapPoint.md` uses `DemoExplanation_snapPoint_lastPanel.png`.
- **For the README:** named after the function it shows, for example `fcn_Path_convertXY2St.png`.
- **Never** a work-item number (W031, T002) in the name, above all not at its start: those numbers are reset or run past 600, and the name then no longer says what the image is for.

## Linking and size

Link an image by a relative path from the document, for example:

    ![The last panel of the demo](../Images/DemoExplanation_snapPoint_lastPanel.png)

GitHub and the Claude app's file pane show these images; VS Code's preview shows them only when the repo folder is open. Keep each image small (a PNG of a figure, or a short GIF) and commit it with the document. Every file must stay under the repo's 20 MB limit; anything larger goes to `LargeData/`, which is never committed.

## Renaming old images

An image named otherwise (after a work item, or a test's output name) is renamed after its use with `git mv`, and every link to it is updated in the same commit. README.md, "Updating an existing repo", has the step.
