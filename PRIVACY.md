# Twenty Genes Privacy Policy

Last updated: December 23, 2026

**In short:** Twenty Genes runs on your own computer. The project never receives the health or genetic information you enter. The only information about your case that the software sends out is a disease name and gene symbol, when you open a disease's details.

## What this policy covers

This policy covers the Twenty Genes software from https://github.com/rishavnandi797/TwentyGenes, including the local website it runs (`web/server.py`).

The project does not run a public Twenty Genes website or online service. If someone else gives you access to a copy they run, that person or organization can access what you enter and is responsible for it. Ask them for their own privacy policy first.

## What the project collects

Nothing. The software has no accounts, analytics, advertising, tracking or cookies, and it does not report usage or errors to the project.

## What you enter and where it goes

You can enter symptoms, medical history, age, sex, ancestry, whether the parents are related, candidate genes, and a DNA variant file (VCF). You can also add the parents' DNA variant files and say whether each parent has the same illness.

- **It is processed on the computer running Twenty Genes.** The website does not save it to disk or to a database.
- **Uploaded files themselves are not kept.** The genes and variants found in the patient's file, and whether each variant was also seen in a parent, stay in memory with your session, along with your other entries and answers.
- **Sessions are temporary.** A session is removed after 6 hours without use, the next time the server handles a session request. Stopping the server clears everything it holds in memory.
- **Error messages** may appear in the terminal window running the server and could include part of what you entered. Check them before sharing them.

Your operating system, browser, backup software or other programs may keep their own copies of files or memory. Twenty Genes does not control that.

## What is sent to others

**ClinicalTrials.gov.** When you open a disease's details, the software automatically searches ClinicalTrials.gov, a U.S. government website, for studies. It sends the disease name and, when available, the gene symbol. It does not send your symptoms, age, sex, ancestry or DNA file.

Like any website, ClinicalTrials.gov can also see the internet address of the computer making the request. A disease name or gene combined with that address could reveal something about your health. To avoid this, don't open disease details, or disconnect from the internet before you do. The rest of the website works without a connection once setup is complete. Search results are kept in memory until the server stops.

**Links you click.** Links to sites such as ClinicalTrials.gov and ClinVar open in your browser. The address may contain a disease, gene or variant, and those sites follow their own privacy policies.

**Setup downloads.** The setup scripts download public reference data from outside sites. Those sites can see your internet address, but no patient information is sent.

**GitHub.** The software is downloaded from GitHub, which handles visitor data under its own privacy policy.

The project does not sell or share your information, because it never receives it.

## Security

By default, only the computer running Twenty Genes can open its website. If you start it with `--host 0.0.0.0`, other devices on your network can reach it. The website has no login and does not encrypt its traffic, so do not use that option with real patient information, and do not put the server on the public internet.

No software is completely secure. You are responsible for protecting your computer and any files you use with it.

## Information about other people

DNA can also reveal information about relatives. Only enter another person's information, including a parent's DNA file, if you have their permission or another legal right to use it. When parents' files are added, the software compares them with the patient's file. If they don't fit together it says so, which can have several causes and could also hint at an unexpected family relationship. It is not a test of family relationships. Clinicians, researchers and organizations must follow the laws and policies that apply to them. The project does not claim that Twenty Genes complies with HIPAA, GDPR or any other specific health privacy law.

## Children

The software can be used with information about a child. That information is handled as described above and is not sent to the project. A parent, guardian or authorized professional should be the one to enter it.

## Published example patients

The example patients come from cases already published in the medical literature and collected in the public Phenopacket Store. They are not users of Twenty Genes.

## Your choices and rights

The project holds none of the information you enter, so it has nothing to look up, correct or delete for you. To clear it from Twenty Genes, stop the server. Files you saved yourself stay on your computer until you delete them.

## Contacting the project

For questions, open an issue at https://github.com/rishavnandi797/TwentyGenes/issues. Issues are public, so **never include health information, DNA data or anything that identifies a patient**. If you post there, the project can see what you wrote and your GitHub username.

## Not medical advice

Twenty Genes is a research prototype. It is not a medical device and must not be used for decisions about real patients. Its results can be wrong. Talk to a qualified clinician about any health concern. The software is provided without warranty under the [MIT License](LICENSE).

## Changes

Changes to this policy will be posted in this file with a new date. If the software begins to collect or send different information, this policy will be updated before that version is released.
