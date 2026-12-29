# Contributing

Corrections and independent checks are welcome.

## Report a mistake

[Open an issue](https://github.com/computationalcore/ramsey-multiplicity/issues) and tell which file or line, what you expected and what you got. With a wrong number, please add the command you ran, your Python version and its output.

## Confirm a result

If you checked a value with your own program, I would like to know, also when it agrees. Open an issue with the value and a link to your code.

## Change something

1. Fork the repository and create a branch for your change.
2. Install the project as the [README](README.md) says.
3. Run the checks:

   ```bash
   cd k8
   python check_k8.py words k8-4096.txt
   python check_k8.py words k8-8192.txt
   python check_k8.py words k8-32768.txt
   python check_k8.py test
   ```

4. Open a pull request to `main` that says what changed and why.
