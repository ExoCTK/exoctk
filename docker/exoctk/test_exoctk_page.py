#!/usr/bin/env python
"""
Script that uses Selenium to test the exoctk website by navigating to all the sub-pages,
entering values into those pages as needed, hitting "submit", and then making sure that
the results page loads. If the results page is supposed to include any specific download
links, also download those files and check that they exist.

The heart of running a page is the "params" dictionary. This is a dictionary describing
which page to load, what to do there before submitting, how to submit, how to make sure
the results page has loaded, and what (if anything) to do after the results page has 
loaded.

The dictionary has the following form:

{
    'url': "http://localhost:5000/",
        This is a string containing the base URL. Because this script is intended
        primarily to be run on the same docker container that exoctk is running on, it
        always looks at localhost, at the port that docker opens for connections.

    'extension': "contam_visibility",
        This is a string containing the sub-page. The driver will effective load the URL
        URL/EXTENSION

    'pre_steps': [
        {
            "type": "print_head"
        }
    ],
        This is a list of dictionaries of steps to run *before* the form has been 
        submitted. The dictionary format is described in the `run_action()` documentation.


    'submit_id': "calculate_contam_submit",
        The id="VALUE" value of the form submit button. String.

    'submit_done_type': By.CLASS_NAME,
        A value of the "by" submodule. See above for more. Or the string "simple_wait" if
        it is known that the calculation will be finished in a certain time.

    'submit_done_id': "bk-Figure",
        What form element *will* be present after the calculation has finished that is
        *not* present until it has finished. Almost always a string.

    'submit_done_value': value
        The time to wait in seconds if submit_done_type is "simple_wait"

    'post_steps': [
        {
            'type': "download",
            'find_by': By.ID,
            'id': "download_csv",
            'file': 'WASP-18_b_NIS_SUBSTRIP256_visibility.csv'
        }
    ]
        This is a list of dictionaries of steps to run after the form results have loaded.
        The dictionary format is described in the `run_action()` documentation.
"""
from datetime import datetime, timezone
from pathlib import Path
import time

from selenium import webdriver
from selenium.common.exceptions import TimeoutException
from selenium.webdriver.common.keys import Keys
from selenium.webdriver.common.by import By
from selenium.webdriver.firefox.options import Options
from selenium.webdriver.firefox.service import Service
from selenium.webdriver.support import expected_conditions as EC
from selenium.webdriver.support.select import Select
from selenium.webdriver.support.wait import WebDriverWait
from tabulate import tabulate


PROGRESS_INTERVAL = 30
PAGE_LOAD_TIMEOUT = 150


def log(message=""):
    """Print an immediately visible, timestamped website-test message."""

    timestamp = datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')
    print(f'[{timestamp}] [website-test] {message}', flush=True)


def print_page_title(url, options, service):
    with webdriver.Firefox(options=options, service=service) as driver:
        log(f'Loading website root: {url}')
        driver.get(url)
        log(f"Title: {driver.title}")
        h1_elements = driver.find_elements(By.TAG_NAME, "h1")
        if len(h1_elements) > 0:
            log(f"Top Title: {h1_elements[0].text}")

def print_table(table_array):
    log(f"\n{tabulate(table_array, headers='firstrow', tablefmt='simple')}")

def print_tables(driver, find_by, id):
    tables = driver.find_elements(find_by, id)
    for table in tables:
        table_list = []
        rows = table.find_elements(By.TAG_NAME, "tr")
        for row in rows:
            row_list = []
            cells = row.find_elements(By.TAG_NAME, "td")
            if len(cells) == 0:
                cells = row.find_elements(By.TAG_NAME, "th")
            for cell in cells:
                row_list.append(cell.text)
            table_list.append(row_list)
        print_table(table_list)

def run_action(driver, action, wait_time=1.0, timeout=10.0):
    """
    Runs arbitrary actions (at least if they're defined below)

    Parameters
    ----------
    driver : selenium web driver
    action : dict (see below)
    wait_time : optional float (default 1.0) 
        Time to wait for a download to finish
    timeout : optional float (default 10.0)
        Time to wait for a button to be clickable.

    Notes
    -----
    The action dictionary must have an "action_type" key that can have any of the values
    below:

    - "print_title": No additional arguments. Prints the page title.
    - "print_head": No additional arguments. Prints the text in the first <h1> tag on the
      page.
    - "print_table": Prints all tables with a given ID. Arguments are:
    
        - "find_by": a By value indicating what parameter to search for
        - "id": a string containing the value of the parameter

    - "print_value": Prints the value of a form element. Arguments are:

        - "find_by": a By value
        - "id": The ID to search for

    - "set_text": Set the value of an input element that can be set by `send_keys()`.
      Arguments are:

            - "find_by": a By value
            - "find_value": string containing the value to search for
            - "value": the value to input to the element

    - "resolve_target": Sets the value of the target field and clicks "resolve".
      Arguments are:

        - "target_id": the ID of the form element where the target can be entered
        - "target": the target to resolve
        - "target_check": ID of a form element that will change when the target is resolved

    - "download": Downloads a file and checks for its existence. Arguments are:

        - "find_by": a By value
        - "id": The value to search for
        - "file": The name of the file that will be downloaded
    """
    wait = WebDriverWait(driver, timeout)

    if action["type"] == "print_title":
        # Print the page title
        log(driver.title)
    elif action["type"] == "print_head":
        # Print the text in the first <h1> element in the page
        h1_elements = driver.find_elements(By.TAG_NAME, "h1")
        if len(h1_elements) > 0:
            log(h1_elements[0].text)
    elif action['type'] == "print_table":
        print_tables(driver, action['find_by'], action['id'])
    elif action['type'] == "print_value":
        element = driver.find_element(action['find_by'], action['id'])
        log(f"Element {action['id']} has value {element.get_attribute('value')}")
    elif action["type"] == "set_text":
        # Set a field whose value can be set with `send_keys()`
        element = driver.find_element(action["find_by"], action["find_value"])
        log(f"Set {action['find_value']} from {element.get_attribute('value')} to {action['value']}")
        element.clear()
        element.send_keys(action["value"])
        log(f"Element {action['find_value']} value is {element.get_attribute('value')}")
    elif action["type"] == "set_option":
        # Set the value of a dropdown select list
        element = driver.find_element(action["find_by"], action["find_value"])
        select_element = Select(element)
        selected_options = [e.text for e in select_element.all_selected_options]
        log(f"Set {action['find_value']} from {selected_options} to {action['value']}")
        select_element.select_by_value(action['value'])
        element = driver.find_element(action["find_by"], action["find_value"])
        select_element = Select(element)
        selected_options = [e.text for e in select_element.all_selected_options]
        log(f"Element {action['find_value']} value is {selected_options}")
    elif action["type"] == "resolve_target":
        # Set the target of observation to the provided value, trigger it.
        # Print out the provided check element before and after to make sure it took.
        check_element = driver.find_element(By.ID, action["target_check"])
        check_value = check_element.get_attribute('value')
        log(f"Element {action['target_check']} before target resolution: {check_value}")
        target = driver.find_element(By.ID, action["target_id"])
        target.send_keys(action['target'])
        resolve = wait.until(EC.element_to_be_clickable((By.ID, "resolve_submit")))
        wait.until(EC.invisibility_of_element_located((By.ID, "MathJax_Message")))
        resolve.click()
        # The server re-renders the form, which is slow when SIMBAD mirrors fail over
        WebDriverWait(driver, 60).until(EC.staleness_of(check_element))
        check_element = driver.find_element(By.ID, action["target_check"])
        check_value = check_element.get_attribute('value')
        log(f"Element {action['target_check']} after target resolution: {check_value}")
    elif action['type'] == "download":
        # MathJax re-typesets the results page and its message can cover the button
        wait.until(EC.invisibility_of_element_located((By.ID, "MathJax_Message")))
        element = wait.until(EC.element_to_be_clickable((action['find_by'], action['id'])))
        element.click()
        driver.implicitly_wait(wait_time)
        file_location = Path(f"/root/Downloads/{action['file']}")
        if file_location.is_file():
            log(f"Downloaded {action['file']}")
            file_location.unlink()
        else:
            raise FileNotFoundError(f"Downloaded file {action['file']} not found")

def do_submit(driver, params, calculation_timeout=2700):
    """
    Finds the submit button, waits for it to be pushable, and pushes it.
    """
    test_name = params['name']
    log(f'[{test_name}] Waiting for submit button #{params["submit_id"]}')
    submit_element = WebDriverWait(driver, 10).until(
        EC.element_to_be_clickable((By.ID, params["submit_id"]))
    )
    WebDriverWait(driver, 10).until(
        EC.invisibility_of_element_located((By.ID, "MathJax_Message"))
    )
    submit_element.click()
    started = time.monotonic()
    log(f'[{test_name}] Submitted; current URL: {driver.current_url}')
    if params['submit_done_type'] == "simple_wait":
        driver.implicitly_wait(params['submit_done_value'])
        log(f'[{test_name}] Configured Selenium implicit wait of '
            f'{params["submit_done_value"]:.1f} seconds for result checks')
    else:
        locator = (params["submit_done_type"], params['submit_done_id'])
        log(f'[{test_name}] Waiting up to {calculation_timeout} seconds for '
            f'result element {locator!r}')
        next_report = PROGRESS_INTERVAL
        while True:
            # The page redirects to /error/... when the background task fails
            if '/error/' in driver.current_url:
                elapsed = time.monotonic() - started
                body = driver.find_element(By.TAG_NAME, 'body').text
                log(f'[{test_name}] Error page reached after {elapsed:.1f} '
                    f'seconds; URL={driver.current_url!r}')
                raise RuntimeError(
                    f'{test_name} failed with an error page after '
                    f'{elapsed:.1f} seconds: {body[:500]!r}')

            if 'internal server error' in driver.title.lower():
                elapsed = time.monotonic() - started
                log(f'[{test_name}] HTTP 500 detected after {elapsed:.1f} '
                    f'seconds; URL={driver.current_url!r}')
                raise RuntimeError(
                    f'{test_name} returned an HTTP 500 page after '
                    f'{elapsed:.1f} seconds; URL={driver.current_url!r}')

            if driver.find_elements(*locator):
                elapsed = time.monotonic() - started
                log(f'[{test_name}] Found result element after '
                    f'{elapsed:.1f} seconds')
                return

            elapsed = time.monotonic() - started
            if elapsed >= calculation_timeout:
                log(f'[{test_name}] Timed out after {elapsed:.1f} seconds; '
                    f'URL={driver.current_url!r}, title={driver.title!r}')
                raise TimeoutException(
                    f'{test_name} did not produce {locator!r} within '
                    f'{calculation_timeout} seconds; URL={driver.current_url!r}, '
                    f'title={driver.title!r}')

            if elapsed >= next_report:
                log(f'[{test_name}] Still waiting for {locator!r}: '
                    f'{elapsed:.0f}/{calculation_timeout} seconds elapsed; '
                    f'URL={driver.current_url}')
                next_report += PROGRESS_INTERVAL
            time.sleep(1)

def do_form(options, service, params):
    """
    Runs all the elements in the pre_steps in order.
    Submits the form.
    Runs all the elements in the post_steps in order.
    """
    test_name = params['name']
    test_started = time.monotonic()
    run_str = f"Running Test {test_name}"
    log()
    log(run_str)
    log("-" * len(run_str))
    with webdriver.Firefox(options=options, service=service) as driver:
        driver.set_page_load_timeout(PAGE_LOAD_TIMEOUT)
        test_url = params['url'] + params['extension']
        log(f'[{test_name}] Loading {test_url}')
        driver.get(test_url)
        log(f'[{test_name}] Page loaded: title={driver.title!r}, '
            f'URL={driver.current_url}')

        for index, action in enumerate(params['pre_steps'], start=1):
            log(f'[{test_name}] Starting pre-step {index}/'
                f'{len(params["pre_steps"])}: {action["type"]}')
            run_action(driver, action)
            log(f'[{test_name}] Finished pre-step {index}/'
                f'{len(params["pre_steps"])}: {action["type"]}')

        # Submit the form
        log(f'[{test_name}] Starting calculation')
        do_submit(driver, params)
        log(f'[{test_name}] Finished calculation')

        # Do all the post-calculation steps
        for index, action in enumerate(params["post_steps"], start=1):
            log(f'[{test_name}] Starting post-step {index}/'
                f'{len(params["post_steps"])}: {action["type"]}')
            run_action(driver, action)
            log(f'[{test_name}] Finished post-step {index}/'
                f'{len(params["post_steps"])}: {action["type"]}')
    elapsed = time.monotonic() - test_started
    log(f'[{test_name}] PASSED in {elapsed:.1f} seconds')
    log("-" * len(run_str))
    log()


if __name__ == "__main__":
    suite_started = time.monotonic()
    log('Starting ExoCTK website test suite')
    # Let's make functions
    options = Options()
    options.binary_location = r'/usr/bin/firefox-esr'
    options.add_argument("--headless")
    service = Service('/usr/bin/geckodriver')

    url = "http://localhost:5000"
    print_page_title(url, options, service)
    log()

    group_integration_params = {
        'name': 'Groups/Integrations',
        'url': "http://localhost:5000/",
        'extension': "groups_integrations",
        'pre_steps': [
            # Print out the page (inline) title
            {"type": "print_head"},
            {
                # Pick a test target and use the "resolve" button to resolve it and set
                # RA/DEC/magnitude/whatever accordingly. We use WASP 18 b
                "type": "resolve_target",
                'target_id': "targname",
                'target': "Wasp 18 b",
                'target_check': "kmag",
            },
        ],
        'submit_id': "calculate_submit",
        'submit_done_type': By.ID,
        'submit_done_id': 'myTable',
        'post_steps': [
            # Groups/Integrations makes 3 tables, each with the ID 'myTable'. This will
            # print them all out so that we can make sure they have useful data.
            {'type': 'print_table', 'find_by': By.ID, 'id': 'myTable'}
        ]
    }
    do_form(options, service, group_integration_params)

    limb_darkening_params = {
        'name': 'Limb Darkening',
        'url': "http://localhost:5000/",
        'extension': "limb_darkening",
        'pre_steps': [
            {"type": "print_head"},
            {
                # Pick a test target and use the "resolve" button to resolve it and set
                # RA/DEC/magnitude/whatever accordingly. We use WASP 18 b
                "type": "resolve_target",
                'target_id': "targname",
                'target': "Wasp 18 b",
                'target_check': "teff",
            },
            {
                "type": "set_option",
                "find_by": By.ID,
                "find_value": "filterselect",
                "value": "NIRCam.F070W.CLEARP.SW"
            },
        ],
        # The main thing that distinguishes the output page from the form submit page is
        # that the output page contains Bokeh figures
        'submit_id': "calculate_submit",
        'submit_done_type': By.CLASS_NAME,
        'submit_done_id': "bk-Figure",
        'post_steps': [
            {
                # The output page contains downloadable results. In the past the team has
                # accidentally broken these downloads, so we want to make sure that they
                # can all be successfully downloaded
                'type': "download",
                'find_by': By.ID,
                'id': "download_coefficients",
                'file': 'ldc_result.csv'
            },
            {
                'type': "download",
                'find_by': By.ID,
                'id': "download_spam_coefficients",
                'file': 'spam_result.csv'
            },
        ]
    }
    do_form(options, service, limb_darkening_params)

    fortney_grid_params = {
        'name': 'Fortney Grid',
        'url': "http://localhost:5000/",
        'extension': "fortney",
        'pre_steps': [
            {"type": "print_head"},
            {
                # The Fortney grid comes up with a default grid that's already set and
                # displayed, so here we just tweak one parameter and then send it back.
                "type": "set_text",
                "find_by": By.ID,
                "find_value": "rstar",
                "value": "2.0"
            },
        ],
        'submit_id': "calculate_submit",
        'submit_done_type': By.CLASS_NAME,
        'submit_done_id': "bk-Figure",
        'post_steps': [
            {
                # The fortney output page has a download, so we test it.
                'type': "download",
                'find_by': By.ID,
                'id': "download_file",
                'file': 'fortney.dat'
            },
        ]
    }
    do_form(options, service, fortney_grid_params)

    generic_grid_params = {
        'name': 'Generic Grid',
        'url': "http://localhost:5000/",
        'extension': "generic",
        'pre_steps': [
            {"type": "print_head"},
            {
                # The generic grid has a range of valid parameters, and will set whatever
                # parameters you enter to their closest equivalents in the grid. Here we
                # choose a set of parameters that should, in fact, be in the grid, and
                # will be valid.
                "type": "set_text",
                "find_by": By.NAME,
                "find_value": "temperature",
                "value": "700"
            },
            {
                "type": "set_text",
                "find_by": By.NAME,
                "find_value": "gravity",
                "value": "10"
            },
            {
                "type": "set_text",
                "find_by": By.NAME,
                "find_value": "r_star",
                "value": "5.5"
            },
            {
                "type": "set_text",
                "find_by": By.NAME,
                "find_value": "r_planet",
                "value": "2.0"
            },
        ],
        'submit_id': "calculate_submit",
        'submit_done_type': By.CLASS_NAME,
        'submit_done_id': "bk-Figure",
        'post_steps': [
            {
                # We test that the download works.
                'type': "download",
                'find_by': By.ID,
                'id': "download_file",
                'file': 'generic.dat'
            },
            {'type': 'print_table', 'find_by': By.ID, 'id': 'myTable'},
        ]
    }
    do_form(options, service, generic_grid_params)

    phase_constraint_params = {
        'name': 'Phase Constraint',
        'url': "http://localhost:5000/",
        'extension': "phase_constraint",
        'pre_steps': [
            {"type": "print_head"},
            {
                # Pick a test target and use the "resolve" button to resolve it and set
                # RA/DEC/magnitude/whatever accordingly. We use WASP 18 b
                "type": "resolve_target",
                'target_id': "targname",
                'target': "Wasp 18 b",
                'target_check': "orbital_period",
            },
        ],
        # In this case, the results page is identical to the input page, except that the
        # 'minimum_phase' and 'maximum_phase' fields have been populated with non-default
        # data. So we can't look for a specific element to be present. Instead, we know
        # that this is a fairly fast calculation, so we just wait a second for it to be
        # done.
        'submit_id': "calculate_submit",
        'submit_done_type': "simple_wait",
        'submit_done_value': 1.0,
        'post_steps': [
            {
                # The phase values are the only thing that changes, so we make sure that
                # they're not set to default values
                'type': "print_value",
                'find_by': By.ID,
                'id': "minimum_phase",
            },
            {
                'type': "print_value",
                'find_by': By.ID,
                'id': "maximum_phase",
            },
        ]
    }
    do_form(options, service, phase_constraint_params)

    contam_visibility_only_params = {
        'name': 'Visibility Check',
        'url': "http://localhost:5000/",
        'extension': "contam_visibility",
        'pre_steps': [
            {"type": "print_head"},
            {
                # Pick a test target and use the "resolve" button to resolve it and set
                # RA/DEC/magnitude/whatever accordingly. We use WASP 18 b
                "type": "resolve_target",
                'target_id': "targname",
                'target': "Wasp 18 b",
                'target_check': "ra",
            },
        ],
        'submit_id': "calculate_submit",
        'submit_done_type': By.CLASS_NAME,
        'submit_done_id': "bk-Figure",
        'post_steps': [
            {
                # There's a test download here
                'type': "download",
                'find_by': By.ID,
                'id': "download_csv",
                'file': 'WASP-18_b_NIS_SUBSTRIP256_visibility.csv'
            }
        ]
    }
    do_form(options, service, contam_visibility_only_params)

    contam_overlap_single_params = {
        'name': 'Contamination/Overlap (single PA check)',
        'url': "http://localhost:5000/",
        'extension': "contam_visibility",
        'pre_steps': [
            {"type": "print_head"},
            {
                # Pick a test target and use the "resolve" button to resolve it and set
                # RA/DEC/magnitude/whatever accordingly. We use WASP 18 b
                "type": "resolve_target",
                'target_id': "targname",
                'target': "Wasp 18 b",
                'target_check': "ra",
            },
            {"type": "set_text", "find_by": By.ID, "find_value": "v3pa", "value": "330"}
        ],
        'submit_id': "calculate_contam_submit",
        'submit_done_type': By.CLASS_NAME,
        'submit_done_id': "bk-Figure",
        'post_steps': [
            {
                # There's a test download
                'type': "download",
                'find_by': By.ID,
                'id': "download_csv",
                'file': 'WASP-18_b_NIS_SUBSTRIP256_visibility.csv'
            }
        ]
    }
    do_form(options, service, contam_overlap_single_params)

    contam_overlap_full_params = {
        # This test takes a lot of time to finish. In the future some targets will be
        # pre-calculated, so we'll probably want to exercise both forms, and/or have a 
        # way to skip this test in particular.
        'name': 'Contamination/Overlap (full field check)',
        'url': "http://localhost:5000/",
        'extension': "contam_visibility",
        'pre_steps': [
            {"type": "print_head"},
            {
                # Pick a test target and use the "resolve" button to resolve it and set
                # RA/DEC/magnitude/whatever accordingly. We use WASP 18 b
                "type": "resolve_target",
                'target_id': "targname",
                'target': "Wasp 18 b",
                'target_check': "ra",
            },
        ],
        'submit_id': "calculate_contam_submit",
        'submit_done_type': By.CLASS_NAME,
        'submit_done_id': "bk-Figure",
        'post_steps': [
            {
                # There's a test download.
                'type': "download",
                'find_by': By.ID,
                'id': "download_csv",
                'file': 'WASP-18_b_NIS_SUBSTRIP256_visibility.csv'
            }
        ]
    }
    do_form(options, service, contam_overlap_full_params)
    log(f'Completed ExoCTK website test suite in '
        f'{time.monotonic() - suite_started:.1f} seconds')
